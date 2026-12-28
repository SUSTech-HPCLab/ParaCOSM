#include "core/inter_executor/inter_executor.h"
#include "matching_executor/Parallel_GraphFlow/parallel_graphflow.h"
#include <algorithm>
#include <cmath>
#include <array>
#include <bit>
#include <tuple>
#include <condition_variable>
#include <mutex>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <numeric>
#include <limits>
#include <memory>
#include <new>
#include <iomanip>
#include <span>
#include <stdexcept>
#include <unordered_set>
#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#include <sys/syscall.h>
#endif

namespace {
using Clock = std::chrono::steady_clock;
constexpr size_t window = 160; // same lookahead as BatchUpdates_OpenMP

// Classify is a pure label test for GraphFlow on an edge-insertion stream.
// A worker owns an entire byte per result. Only the caller selects the first
// unsafe entry, after joining ALL workers.
class Window {
    const std::vector<InsertUnit>& stream;
    matching& engine;
    tf::Executor* pool;
    tf::Taskflow tasks;
    size_t start = 0, length = 0;
    const size_t threads;
    std::vector<uint8_t> safe;
    void classify(size_t worker) {
        const size_t lo = length*worker/threads, hi = length*(worker+1)/threads;
        for (size_t j = lo; j < hi; ++j) {
            const auto& e = stream[start+j];
            safe[j] = engine.Classify(e.id1, e.id2, e.label);
        }
    }
public:
    size_t calls = 0, tested = 0;
    double ms = 0;
    Window(const std::vector<InsertUnit>& s, matching& m, tf::Executor* p, size_t t)
        : stream(s), engine(m), pool(p), threads(t) {
        if (pool)
            for (size_t i = 0; i < threads; ++i)
                tasks.emplace([this,i]{ classify(i); });
    }
    size_t firstUnsafe(size_t cursor, bool rescan) {
        if (rescan || cursor == start+length) {
            auto t = Clock::now();
            start = cursor;
            // GraphFlow tests immutable labels only. Classify the available
            // suffix once, without applying or searching any future edge.
            length = rescan ? std::min(window,stream.size()-start) : stream.size()-start;
            safe.resize(length);
            if (pool && pool->this_worker_id() >= 0) pool->corun(tasks);
            else if (pool) pool->run(tasks).get();
            else {
                #pragma omp parallel for num_threads(threads) schedule(static)
                for (size_t i = 0; i < threads; ++i) classify(i);
            }
            ++calls;
            tested += length;
            ms += std::chrono::duration<double, std::milli>(Clock::now()-t).count();
        }
        // The cached suffix is consumed in input order. Do not advance past
        // the next unsafe edge until its complete search has returned.
        while (cursor < start+length && safe[cursor-start]) ++cursor;
        return cursor;
    }
    size_t end() const { return start+length; }
};

// Advise only full pages owned by this allocation. Ordinary pages work too.
void largePages(uint *data, size_t n) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (n < (1u << 20))
        return;
    const long page = sysconf(_SC_PAGESIZE);
    if (page <= 0)
        return;
    const auto a = reinterpret_cast<uintptr_t>(data);
    const auto begin = (a + page - 1) / page * page;
    const auto end = (a + sizeof(uint) * n) / page * page;
    if (end > begin)
        madvise(reinterpret_cast<void *>(begin), end - begin, MADV_HUGEPAGE);
#endif
}

// Keep the original graph and query labels for Classify and writeback.
// When the alphabet is wide, map distinct query labels injectively into
// the existing small-label engine. One additional code covers all other
// data labels. It can never satisfy a query vertex.
struct Projection {
    Graph pattern;
    std::unique_ptr<uint[]> codes;
    uint width = 0;
    Projection(const Graph &g, const Graph &q, bool labelled, size_t threads) {
        if (labelled || g.NumELabels() > 1 || q.NumELabels() > 1 ||
            g.NumVLabels() <= 16 || g.NumVLabels() > 65536)
            return;
        std::vector<uint> map(g.NumVLabels(), NOT_EXIST);
        uint n = 0;
        for (auto l : q.vlabels_) {
            if (l >= map.size())
                return;
            if (map[l] == NOT_EXIST)
                map[l] = n++;
        }
        if (n >= 16)
            return;
        width = n + 1;
        pattern = q;
        for (auto &l : pattern.vlabels_)
            l = map[l];
        for (auto &l : map)
            if (l == NOT_EXIST)
                l = n;
        // Parallel first touch. Every element is assigned in the projection.
        codes.reset(new uint[g.NumVertices()]);
        largePages(codes.get(), g.NumVertices());
#pragma omp parallel for schedule(static) num_threads(threads)
        for (size_t v = 0; v < g.NumVertices(); ++v)
            codes[v] = g.vlabels_[v] == NOT_EXIST ? n : map[g.vlabels_[v]];
    }
};

// A run is identified by the neighbour label AND the edge label.
// Number runs independently for each source label, so the footprint
// depends on the widest query role, not the size of the label product.
struct EdgeRuns {
    size_t vl = 0, el = 0;
    std::vector<uint8_t> table;
    std::vector<uint> width;
    uint maxWidth = 0;
    struct Role {
        uint32_t adjacent = 0, need = 0;
        std::array<uint8_t, 32> slot{};
    };
    std::array<Role, 32> roles{};
    std::array<uint, 32> conflict{}, siblings{};
    std::array<uint, 17> edge{};
    // A collision can only cause an extra exact type lookup.
    std::array<uint64_t, 256> allowed{};
    uint32_t all = 0, changing = 0, internal = 0;
    struct BoundStep {
        uint role, parents, exclude;
        bool last;
    };
    // The first two roles are the anchor. The rest of the joined
    // order can be executed without rescanning the entire frontier.
    std::vector<std::vector<BoundStep>> compiled;
    void compile(const std::vector<std::vector<uint>> &orders, uint64_t inputTypes) {
        for (uint c = 1; c <= maxWidth; ++c)
            if (inputTypes & (uint64_t{1} << (edge[c] & 63)))
                changing |= 1u << c;
        compiled.reserve(orders.size());
        for (const auto &order : orders) {
            auto &steps = compiled.emplace_back();
            steps.reserve(order.size() - 2);
            uint bound = (1u << order[0]) | (1u << order[1]);
            for (size_t i = 2; i < order.size(); ++i) {
                const auto role = order[i];
                steps.push_back({role, roles[role].adjacent & bound,
                                 conflict[role] & bound, i + 1 == order.size()});
                bound |= 1u << role;
            }
        }
    }
    std::vector<std::pair<uint, uint>> anchors;
    EdgeRuns(const Graph &g, const Graph &q, bool labelled) {
        if (!labelled && g.NumELabels() <= 1 && q.NumELabels() <= 1)
            return;
        vl = g.NumVLabels();
        el = q.NumELabels();
        if (!vl || vl > 256 || !el || el > 65536 / (vl * vl))
            return;
        table.resize(vl * vl * el);
        width.resize(vl);
        for (uint v = 0; v < q.NumVertices(); ++v) {
            const auto &ids = q.GetNeighbors(v), &edges = q.GetNeighborLabels(v);
            for (size_t i = 0; i < ids.size(); ++i) {
                const auto x = q.vlabels_[v], y = q.vlabels_[ids[i]];
                if (x >= vl || y >= vl || edges[i] >= el) {
                    maxWidth = 0;
                    return;
                }
                allowed[x] |= uint64_t{1} << (edges[i] & 63);
                auto &c = table[(edges[i] * vl + x) * vl + y];
                if (!c) {
                    if (width[x] >= 16) {
                        maxWidth = 0;
                        return;
                    }
                    c = ++width[x];
                    maxWidth = std::max(maxWidth, width[x]);
                }
                if (vl == 1) {
                    if (ids.size() > 1)
                        internal |= 1u << v;
                    all |= 1u << v;
                    roles[v].adjacent |= 1u << ids[i];
                    roles[v].slot[ids[i]] = c;
                    auto &need = roles[v].need;
                    uint bit = 1u << (c - 1);
                    need |= bit | ((need & bit) << 16);
                    edge[c] = edges[i];
                }
            }
        }
    }
    uint code(uint x, uint y, uint e) const {
        return e >= el ? 0 : table[(e * vl + x) * vl + y];
    }
};

// Label runs are a view of the CURRENT graph. Only the endpoints changed by
// AddEdge can need rebuilding in mutable mode. The parallel mode
// reads an immutable copy, independent of physical adjacency writeback.
struct Rows {
    const Graph &data;
    const std::span<const uint> labels;
    const size_t stride, vertices;
    const bool by_label;
    std::unique_ptr<uint[]> offsets;
    std::unique_ptr<uint[]> edge_labels;
    std::unique_ptr<uint[]> targets;
    std::unique_ptr<uint32_t[]> masks;
    // Borrowed from Support during the initial parallel packing pass.
    uint *summary = nullptr;

    const EdgeRuns *const runs;
    const bool skipOther;
    static constexpr size_t span = 1024;
    std::vector<size_t> blocks;
    explicit Rows(const Graph &g, const Graph &query, bool mutable_rows, size_t threads, bool labelled_updates,
                  const Projection *projection = nullptr, const EdgeRuns *typed = nullptr)
        : data(g), labels(projection ? projection->codes.get() : g.vlabels_.data(), g.NumVertices()),
          stride(typed ? typed->maxWidth + 2 : projection ? projection->width + 1 :
                 g.NumVLabels() <= 16 ? g.NumVLabels() + 1 : 2),
          vertices(g.NumVertices()), by_label(projection || g.NumVLabels() <= 16), offsets(new uint[stride * vertices]),
          runs(typed), skipOther((typed || projection) && !std::getenv("PCSM_SAFE_VERIFY")) {
        // Reserve slots by endpoint count only. The end offset of each run
        // advances exclusively from the current graph after an actual AddEdge.
        if (g.updates_vec_.size() > std::numeric_limits<uint>::max() / 2)
            throw std::length_error("too many adjacency entries");
        size_t used = 0;
        if (mutable_rows) {
            std::fill_n(offsets.get(), stride * vertices, 0u);
            for (const auto &e : g.updates_vec_) {
                ++offsets[stride * e.id1];
                ++offsets[stride * e.id2];
            }
            for (size_t v = 0; v < vertices; ++v) {
                size_t room = offsets[stride * v] + size_t(g.GetDegree(v));
                std::fill_n(offsets.get() + stride * v, stride, static_cast<uint>(used));
                used += room;
            }
        } else {
            // The immutable view is populated by buildBlock after this scan.
            // Only write each offset once, while packing its row.
            blocks.resize((vertices + span - 1) / span);
#pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t k = 0; k < blocks.size(); ++k) {
                size_t n = 0;
                for (size_t v = k * span; v < std::min(vertices, (k + 1) * span); ++v)
                    if (!skipOther || usedSource(v))
                        n += g.GetDegree(v);
                blocks[k] = n;
            }
            for (auto &block : blocks) {
                auto n = block;
                block = used;
                used += n;
            }
        }
        if (used > std::numeric_limits<uint>::max())
            throw std::length_error("adjacency capacity");
        targets.reset(new uint[used]);
        if (!mutable_rows) {
            // Fault in independent regions concurrently before workers start
            // packing adjacent rows. Correctness is independent of page size.
            largePages(offsets.get(), stride * vertices);
            largePages(targets.get(), used);
            constexpr size_t step = (2u << 20) / sizeof(uint);
            const size_t blocksA = (stride * vertices + step - 1) / step;
            const size_t blocksB = (used + step - 1) / step;
#pragma omp parallel for schedule(static, 1) num_threads(threads)
            for (size_t j = 0; j < blocksA + blocksB; ++j) {
                if (j < blocksA)
                    offsets[j * step] = 0;
                else
                    targets[(j - blocksA) * step] = 0;
            }
        }
        if (query.NumELabels() > 1 || data.NumELabels() > 1 ||
            labelled_updates)
            edge_labels.reset(new uint[used]);
        if (runs || (!mutable_rows && by_label && !edge_labels && query.NumEdges() > query.NumVertices()))
            masks.reset(new uint32_t[vertices]);
    }
    bool grouped() const { return by_label; }
    bool usedSource(uint v) const {
        return runs ? labels[v] < runs->vl && runs->width[labels[v]] : labels[v] != stride - 2;
    }
    void fillTyped(uint v, const std::vector<uint> &ids) {
        auto off = offsets.get() + stride * v;
        const auto &edges = data.GetNeighborLabels(v);
        std::array<uint, 17> freq{}, pos{};
        const auto x = labels[v];
        // Holes in the vertex numbering have no incident edges.
        const uint64_t filter = x < runs->vl ? runs->allowed[x] : 0;
        const bool stage = skipOther && runs->vl > 1;
        auto bucket = [&](size_t j) {
            if (stage && !(filter & (uint64_t{1} << (edges[j] & 63))))
                return 0u;
            return runs->code(x, labels[ids[j]], edges[j]);
        };
        // Most rows keep very few typed neighbours. Stage only those
        // hits, retaining order. Overflow takes the ordinary second pass.
        struct Hit { uint to, edge, group; };
        std::array<Hit, 32> hits;
        size_t kept = 0;
        if (stage) {
            for (size_t j = 0; j < ids.size(); ++j) {
                const uint b = bucket(j);
                if (!b)
                    continue;
                ++freq[b];
                if (kept < hits.size())
                    hits[kept] = {ids[j], edges[j], b};
                ++kept;
            }
        } else {
            for (size_t j = 0; j < ids.size(); ++j)
                ++freq[bucket(j)];
        }
        if (skipOther)
            freq[0] = 0;
        uint32_t mask = 0;
        for (uint i = 0; i + 1 < stride; ++i) {
            pos[i] = off[i];
            off[i + 1] = off[i] + freq[i];
            if (i)
                mask |= (uint32_t(freq[i] > 0) | (uint32_t(freq[i] > 1) << 16)) << (i - 1);
        }
        masks[v] = mask;
        if (stage && kept <= hits.size()) {
            for (size_t j = 0; j < kept; ++j) {
                const auto p = pos[hits[j].group]++;
                targets[p] = hits[j].to;
                edge_labels[p] = hits[j].edge;
            }
            return;
        }
        for (size_t j = 0; j < ids.size(); ++j) {
            const auto b = bucket(j);
            if (!b && skipOther)
                continue;
            const auto p = pos[b]++;
            targets[p] = ids[j];
            edge_labels[p] = edges[j];
        }
    }
    void buildBlock(size_t k, const std::vector<std::vector<uint>> &adj) {
        size_t pos = blocks[k];
        for (size_t v = k * span; v < std::min(vertices, (k + 1) * span); ++v) {
#if defined(__GNUC__) || defined(__clang__)
            if (v + 16 < std::min(vertices, (k + 1) * span)) {
                if (runs && skipOther) {
                    if (usedSource(v + 16))
                        __builtin_prefetch(data.GetNeighborLabels(v + 16).data());
                } else
                    __builtin_prefetch(adj[v + 16].data());
            }
#endif
            if (skipOther && !usedSource(v)) {
                if (masks)
                    masks[v] = 0;
                continue;
            }
            const auto &ids = adj[v];
            offsets[stride * v] = pos;
            if (runs) {
                fillTyped(v, ids);
                pos = offsets[stride * v + stride - 1];
            } else {
                fill(v, ids);
                pos += ids.size();
            }
        }
    }
    void refresh(uint v) {
        auto off = offsets.get() + stride * v;
        const auto &ids = data.GetNeighbors(v);
        if (off[stride - 1] - off[0] == ids.size())
            return;
        fill(v, ids);
    }
    void fill(uint v, const std::vector<uint> &ids) {
        auto off = offsets.get() + stride * v;
        if (!grouped()) {
            std::copy(ids.begin(), ids.end(), targets.get() + off[0]);
            if (edge_labels) {
                const auto &labels = data.GetNeighborLabels(v);
                std::copy(labels.begin(), labels.end(), edge_labels.get() + off[0]);
            }
            off[1] = off[0] + ids.size();
            return;
        }
        std::array<uint, 16> freq{};
        for (uint w : ids)
            ++freq[labels[w]];
        std::array<uint, 16> pos{};
        for (size_t i = 1; i < stride; ++i) {
            off[i] = freq[i - 1] + off[i - 1];
            pos[i - 1] = off[i - 1];
        }
        if (masks || summary) {
            // A single mask summarizes both occurrence thresholds.
            uint32_t mask = 0;
            for (uint i = 0; i + 1 < stride; ++i)
                mask |= (uint32_t(freq[i] > 0) | (uint32_t(freq[i] > 1) << 16)) << i;
            (summary ? summary : masks.get())[v] = mask;
        }
        if (!edge_labels) {
            for (uint w : ids)
                targets[pos[labels[w]]++] = w;
            return;
        }
        const auto &edgeTypes = data.GetNeighborLabels(v);
        for (size_t k = 0; k < ids.size(); ++k) {
            const uint w = ids[k];
            const auto j = pos[labels[w]]++;
            targets[j] = w;
            edge_labels[j] = edgeTypes[k];
        }
    }
    std::span<const uint> neighbors(uint v, uint label) const {
        auto off = offsets.get() + stride * v + label;
        return {targets.get() + off[0], off[1] - off[0]};
    }
    std::span<const uint> range(uint v, uint label) const {
        if (!grouped())
            label = 0;
        if (label >= stride - 1)
            return {};
        return neighbors(v, label);
    }
    // ptr always refers to an element of a range returned above.
    uint edgeLabel(const uint *ptr) const { return edge_labels ? edge_labels[ptr - targets.get()] : 0; }
};

struct Required { uint parent, edge; };
struct Step {
    uint label, role;
    std::vector<Required> back;
    std::vector<uint> same;
    size_t factor_at = 0;
    bool paired = false;
    uint8_t leafA = 0, leafB = 0;
    uint32_t need = 0;
    bool simple = false;
    bool finish = false;
    // Valid prefix positions are 0..31. Reserve an out-of-range key
    // for a factored two-edge arm in the existing memo dispatch.
    static constexpr uint8_t arm = 32;
    uint8_t keyA = 0, keyB = 0, keyC = 0;
    uint8_t boundNeighbors = 0;
    bool localLeaf = false;
    bool reusePair = false;
};
using Plan = std::vector<Step>;
using Path = std::array<uint,32>;
struct Prefix { uint c,d; };

// An eight-cycle minus its newly inserted edge is a seven-hop path.
// Derive both orientations from the query, independent of its vertex IDs.
struct Route8 {
    std::array<uint,6> label{};
    bool valid = false;

    Route8(const Graph& q, uint a, uint b) {
        if (q.NumVertices()!=8) return;
        for (uint i=0; i<8; ++i) if (q.GetDegree(i)!=2) return;
        uint prev=b, at=a;
        for (size_t i=0; i<7; ++i) {
            auto& ns=q.GetNeighbors(at);
            size_t k=ns[0]==prev ? 1 : 0;
            prev=at;
            at=ns[k];
            if (i<6) {
                if (at==a || at==b) return;
                label[i]=q.GetVertexLabel(at);
            }
        }
        valid=at==b;
    }
};

struct Cycle8 {
    struct Partial { uint mid, x, y; int next; };
    static constexpr size_t buckets=1024, capacity=65536;
    std::array<int,buckets> head;
    std::unique_ptr<Partial[]> left{new Partial[capacity]};
    const Rows& rows;
    explicit Cycle8(const Rows& rows) : rows(rows) {}

    // No state survives from the previous search except the allocated space.
    // On overflow the caller retries this anchor with the regular DFS.
    bool count(const Route8& route, uint a, uint b, size_t& total) {
        head.fill(-1);
        size_t used=0;
        const auto& l=route.label;

        for (uint x: rows.neighbors(a,l[0])) {
            if (x==a || x==b) continue;
            for (uint y: rows.neighbors(x,l[1])) {
                if (y==a || y==b || y==x) continue;
                for (uint m: rows.neighbors(y,l[2])) {
                    if (m==a || m==b || m==x || m==y) continue;
                    if (used==capacity) return false;
                    auto& first=head[m%buckets];
                    left[used++]={m,x,y,first};
                    first=int(used-1);
                }
            }
        }
        if (!used) return true;
        for (uint u: rows.neighbors(b,l[5])) {
            if (u==a || u==b) continue;
            for (uint v: rows.neighbors(u,l[4])) {
                if (v==a || v==b || v==u) continue;
                for (uint w: rows.neighbors(v,l[3])) {
                    if (w==a || w==b || w==u || w==v) continue;
                    for (uint m: rows.neighbors(w,l[2])) {
                        if (m==u || m==v || m==w) continue;
                        for (int i=head[m%buckets]; i>=0; i=left[i].next) {
                            const auto& p=left[i];
                            total += (p.mid==m) & (p.x!=u) & (p.x!=v) & (p.x!=w) &
                                     (p.y!=u) & (p.y!=v) & (p.y!=w);
                        }
                    }
                }
            }
        }
        return true;
    }
};

std::vector<Plan> makePlans(const Graph &query, const std::vector<std::vector<uint>> &orders) {
    std::vector<Plan> plans;
    for (const auto &order : orders) {
        Plan p;
        for (uint u : order) {
            Step step{query.GetVertexLabel(u), 1u << u, {}, {}};
            const auto &ns = query.GetNeighbors(u);
            for (uint i = 0; i < p.size(); ++i) {
                if (step.label == p[i].label)
                    step.same.push_back(i);
                auto it = std::lower_bound(ns.begin(), ns.end(), order[i]);
                if (it != ns.end() && *it == order[i])
                    step.back.push_back({i, query.GetNeighborLabels(u)[it - ns.begin()]});
            }
            if (!p.empty() && step.back.empty())
                throw std::invalid_argument("disconnected query");
            p.push_back(std::move(step));
        }
        // A terminal leaf becomes independent once its parent and all
        // earlier vertices of its label are bound (injective matching).
        if (p.size() > 3 && p.back().back.size() == 1) {
            auto &last = p.back();
            size_t d = std::max<size_t>(2, last.back.front().parent + 1);
            for (uint k : last.same)
                d = std::max<size_t>(d, k + 1);
            if (d + 1 < p.size())
                last.factor_at = d;
        }
        plans.push_back(std::move(p));
    }
    return plans;
}

struct Search {

    Rows rows;
    std::unique_ptr<Cycle8> cycle;
    size_t joined=0, retries=0;
    std::vector<Route8> forward, reverse;
    std::vector<Plan> plans;
    const std::vector<std::vector<uint>>& orders;
    const size_t threads, threshold;
    tf::Executor* pool;
    std::vector<tf::Taskflow> flows;
    std::vector<Prefix> work;
    std::vector<size_t> results;
    const Plan* plan = nullptr;
    Path root{};
    size_t slots = 0;
    alignas(64) std::atomic<size_t> next{0};
    size_t forks = 0, parallel_items = 0;

    Search(const Graph& data, const Graph& query, const std::vector<std::vector<uint>>& orders,
           size_t threads, tf::Executor* pool, size_t threshold, bool labelled)
        : rows(data, query, true, 1, labelled), orders(orders), threads(threads), threshold(threshold), pool(pool), results(threads) {
        for (auto& order : orders) {
            forward.emplace_back(query,order[0],order[1]);
            reverse.emplace_back(query,order[1],order[0]);
        }
        plans=makePlans(query,orders);
        if (!rows.edge_labels && rows.grouped() && !forward.empty() && forward.front().valid)
            cycle=std::make_unique<Cycle8>(rows);
        auto build = [&](size_t lo) {
            for (size_t v=lo; v<std::min(lo+512, rows.vertices); ++v) rows.refresh(v);
        };
        if (pool) {
            tf::Taskflow init;
            for (size_t v=0; v<rows.vertices; v+=512) init.emplace([&,v]{build(v);});
            pool->run(init).get();
            // Keep a reusable graph for each power-of-two team size.
            // Smaller frontiers need fewer runnable tasks, even with a fixed pool.
            for (size_t slots=1;; slots=std::min(2*slots,threads)) {
                auto& graph=flows.emplace_back();
                for (size_t i=0; i<slots; ++i) graph.emplace([this,i]{run(i);});
                if (slots==threads) break;
            }
        } else {
            #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
            for (size_t v=0; v<rows.vertices; v+=512) build(v);
        }
    }

    // General fallback for other queries, multi-label edges and oversized joins.
    template<class F>
    void expand(Path& path, size_t depth, F accept) const {
        const auto& step = (*plan)[depth];
        auto pivot = step.back.front();
        auto candidates = rows.range(path[pivot.parent], step.label);
        for (size_t i=1; i<step.back.size(); ++i) {
            auto b = step.back[i];
            auto other = rows.range(path[b.parent], step.label);
            if (other.size() < candidates.size()) { pivot=b; candidates=other; }
        }
        for (const uint& v : candidates) {
            if (rows.edgeLabel(&v) != pivot.edge || (!rows.grouped() && rows.data.vlabels_[v] != step.label)) continue;
            if (std::find(path.begin(),path.begin()+depth,v) != path.begin()+depth) continue;
            bool ok = true;
            for (auto b : step.back) {
                if (b.parent == pivot.parent) continue;
                auto list = rows.range(path[b.parent],step.label);
                auto it = std::lower_bound(list.begin(),list.end(),v);
                if (it==list.end() || *it!=v || rows.edgeLabel(&*it)!=b.edge) { ok=false; break; }
            }
            if (ok) { path[depth]=v; accept(); }
        }
    }
    size_t dfs(Path& path, size_t depth) const {
        if (depth == plan->size()) return 1;
        size_t matches=0;
        expand(path, depth, [&]{matches+=dfs(path,depth+1);});
        return matches;
    }
    size_t subtree(Path& path, Prefix p) const {
        path[2]=p.c;
        path[3]=p.d;
        return dfs(path,4);
    }
    void run(size_t slot) {
        Path path=root;
        size_t matches=subtree(path,work[slot]);
        while (work.size()>slots) {
            auto i=next.fetch_add(1,std::memory_order_relaxed);
            if (i>=work.size()) break;
            matches+=subtree(path,work[i]);
        }
        results[slot]=matches;
    }
    size_t count(uint order, const std::vector<uint>& mapping) {
        plan=&plans[order];
        root[0]=mapping[orders[order][0]];
        root[1]=mapping[orders[order][1]];
        rows.refresh(root[0]);
        rows.refresh(root[1]);
        if (cycle && forward[order].valid) {
            const auto& route=forward[order];
            for (auto l:route.label) if (l>=rows.stride-1) return 0;
            ++joined;
            uint a=root[0], b=root[1];
            auto n=rows.neighbors(a,route.label[0]).size();
            auto m=rows.neighbors(b,route.label[5]).size();
            if (!n || !m) return 0;
            size_t found=0;
            // Use the narrower first frontier on the four-hop side.
            if (n<m ? cycle->count(reverse[order],b,a,found)
                    : cycle->count(route,a,b,found)) return found;
            ++retries;
        }
        if (plan->size()<=4) return dfs(root,2);
        work.clear();
        expand(root,2,[&]{
            expand(root,3,[&]{ work.push_back({root[2],root[3]}); });
        });
        if (work.empty() || work.size() < threshold) {
            size_t matches=0;
            for (auto p : work) matches+=subtree(root,p);
            return matches;
        }
        ++forks;
        parallel_items+=work.size();
        size_t bucket=0;
        slots=1;
        while (slots < threads && std::min(2*slots,threads) <= work.size()) {
            slots=std::min(2*slots,threads);
            ++bucket;
        }
        next.store(slots,std::memory_order_relaxed);
        if (pool && pool->this_worker_id() >= 0) pool->corun(flows[bucket]);
        else if (pool) pool->run(flows[bucket]).get();
        else {
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t i=0; i<slots; ++i) run(i);
        }
        return std::accumulate(results.begin(),results.begin()+slots,size_t{0});
    }
};

struct Directions {
    std::array<uint, 8> fwd{}, rev{};
};
std::vector<Directions> cyclePaths(const Graph &q, const Rows &rows,
                                   const std::vector<std::vector<uint>> &orders) {
    size_t n = q.NumVertices();
    if (!rows.grouped() || rows.edge_labels || n < 5 || n > 10)
        return {};
    for (uint v = 0; v < n; ++v)
        if (q.GetVertexLabel(v) >= rows.stride - 1 || q.GetDegree(v) != 2)
            return {};
    std::vector<Directions> routes;
    for (const auto &order : orders) {
        Directions r;
        uint prev = order[1], at = order[0];
        for (size_t i = 0; i < n - 2; ++i) {
            auto &ns = q.GetNeighbors(at);
            uint next = ns[ns[0] == prev];
            if (next == order[0] || next == order[1])
                return {};
            r.fwd[i] = r.rev[n - 3 - i] = q.GetVertexLabel(next);
            prev = at;
            at = next;
        }
        if (q.GetNeighbors(at)[0] != order[1] && q.GetNeighbors(at)[1] != order[1])
            return {};
        routes.push_back(r);
    }
    return routes;
}
// Sample once per parallel region. Without a binding policy or OS support,
// keep one shared pool. Node placement never affects update visibility.
constexpr bool localStealing = true;
unsigned currentNode() {
#if defined(__linux__) && defined(SYS_getcpu)
    unsigned node;
    if (omp_get_proc_bind() != omp_proc_bind_false &&
        syscall(SYS_getcpu, nullptr, &node, nullptr) == 0)
        return node;
#endif
    return 0;
}

// Two directed list nodes per accepted edge, built once for the whole team.
// Only following a head published to this worker makes a node reachable.
struct Delta {
    static constexpr uint none = std::numeric_limits<uint>::max();
    struct Link {
        uint to, edge, next, label;
    };
    std::unique_ptr<Link[]> links;
    // Contiguous same-edge runs in an incoming list. Each skip points
    // to the first *older* link outside that run. No visibility test.
    struct Run { uint next, count; };
    std::unique_ptr<Run[]> runs;
    void indexRuns(uint p) {
        while (p != none) {
            uint first = p, count = 0;
            do {
                p = links[p].next;
                ++count;
            } while (p != none && links[p].edge == links[first].edge);
            for (uint j = first; j != p; j = links[j].next)
                runs[j] = {p, count--};
        }
    }
    std::unique_ptr<uint[]> scratch;
    // Keep all immutable boundary snapshots in a single contiguous arena.
    std::unique_ptr<uint[]> snapshots;
    std::vector<uint *> seeds;
    // On sparse streams, each touched vertex already owns a unique
    // terminal link in scratch. Use its index plus one as the row slot.
    // Untouched vertices share slot zero (none + 1 wraps to zero).
    // The slot identifies a vertex only. Visibility still follows the
    // private list head advanced in exact stream order.
    bool sparse = false;
    // Links are stored in pairs, in stream order. Walk each row backwards
    // during initialization only, recording the incoming list head
    // at each partition boundary. Searches only follow published heads.
    void seedRow(uint v, size_t band) {
        auto p = scratch[v];
        if (sparse) {
            if (p == none)
                return;
            v = p + 1;
        }
        for (size_t k = seeds.size(); k; --k) {
            while (p != none && p >= 2 * k * band)
                p = links[p].next;
            seeds[k - 1][v] = p;
        }
    }
    Delta(size_t vertices, size_t n) : links(new Link[2 * n]), scratch(new uint[vertices]) {}

    std::vector<unsigned> nodes;
    template<class Index>
    void build(const std::vector<InsertUnit> &stream, std::span<const uint> labels, size_t threads,
               std::vector<uint> &selected, Rows &rows, const std::vector<std::vector<uint>> &adj, Index &index) {
        // A small subset of workers scans the filtered edges in input order.
        // Each owns disjoint blocks of rows. Test duplicates at the smaller
        // endpoint so opposite directions always use the same row.
        // The remaining workers pack the initial adjacency concurrently.
        bool compact = false;
        nodes.resize(threads);
        size_t active = 0;
#pragma omp parallel num_threads(threads) reduction(|| : compact)
        {
            const size_t tid = omp_get_thread_num();
            nodes[tid] = currentNode();
            if (!tid)
                active = omp_get_num_threads();
            if (index.requested) {
#pragma omp barrier
#pragma omp single
                { index.allocate(rows, nodes, active); }
            }
            // Stripe whole row blocks to balance hot low-numbered vertices.
            // Each owner scans the same stream, so bound the number of scans.
            const auto owners = std::bit_floor(static_cast<unsigned>(
                std::clamp(omp_get_num_threads() / 4, 1, 4)));
            if (tid < owners) {
                for (size_t k = tid; k < rows.blocks.size(); k += owners)
                    std::fill(scratch.get() + k * Rows::span,
                              scratch.get() + std::min(labels.size(), (k + 1) * Rows::span), none);
                // For long rows, defer the exact check until the owner's
                // list is complete. Check each unordered pair at min(x,y).
                std::vector<uint> hubs;
                auto append = [&](uint j, uint x, uint y, uint label) {
                    if (((x / Rows::span) & (owners - 1)) != tid)
                        return;
                    if (x < y && !compact) {
                        uint examined = 0;
                        for (uint p = scratch[x]; p != none; p = links[p].next) {
                            if (links[p].to == y) {
                                compact = true;
                                break;
                            }
                            if (++examined == 128) {
                                hubs.push_back(x);
                                break;
                            }
                        }
                    }
                    links[j] = {y, label, scratch[x], labels[y]};
                    scratch[x] = j;
                };
                for (uint j = 0; j < selected.size(); ++j) {
                    const auto &e = stream[selected[j]];
                    append(2 * j, e.id1, e.id2, e.label);
                    append(2 * j + 1, e.id2, e.id1, e.label);
                }
                if (!compact && !hubs.empty()) {
                    std::sort(hubs.begin(), hubs.end());
                    hubs.erase(std::unique(hubs.begin(), hubs.end()), hubs.end());
                    std::vector<uint> neighbors;
                    for (uint x : hubs) {
                        neighbors.clear();
                        for (auto p = scratch[x]; p != none; p = links[p].next)
                            if (x < links[p].to)
                                neighbors.push_back(links[p].to);
                        std::sort(neighbors.begin(), neighbors.end());
                        if (std::adjacent_find(neighbors.begin(), neighbors.end()) != neighbors.end()) {
                            compact = true;
                            break;
                        }
                    }
                }
            }
#pragma omp for schedule(dynamic, 1)
            for (size_t k = 0; k < rows.blocks.size(); ++k) {
                rows.buildBlock(k, adj);
                index.finishBlock(rows, k, nodes[tid]);
            }
        }
        // Only rebuild if a repeated pair was found. The first occurrence wins in either direction.
        nodes.resize(active);
        if (compact) {
            std::unordered_set<uint64_t> seen;
            seen.reserve(selected.size());
            std::fill_n(scratch.get(), labels.size(), none);
            size_t n = 0;
            for (uint i : selected) {
                const auto &e = stream[i];
                const uint x = e.id1, y = e.id2;
                const auto pair = (uint64_t(std::min(x, y)) << 32) | std::max(x, y);
                if (!seen.insert(pair).second)
                    continue;
                links[2 * n] = {y, e.label, scratch[x], labels[y]};
                links[2 * n + 1] = {x, e.label, scratch[y], labels[x]};
                scratch[x] = 2 * n;
                scratch[y] = 2 * n + 1;
                selected[n++] = i;
            }
            selected.resize(n);
        }
    }
};

// Full-stream support is a necessary condition, never proof of a
// visible edge. Refine role domains by one-hop constraints before
// publishing them. No worker observes a partially refined domain.
void refine(Rows &rows, const Delta &delta, EdgeRuns &types, size_t threads) {
    auto n = rows.vertices;
    auto &roles = types.roles;
    std::unique_ptr<uint[]> next(new uint[n]);
    std::vector<std::array<uint, 32>> conflicts(threads);
#pragma omp parallel num_threads(threads)
    {
#pragma omp for schedule(static)
        for (uint v = 0; v < n; ++v) {
            const auto have = rows.masks[v];
            uint possible = 0;
            if (have)
                for (uint mask = types.all; mask; mask &= mask - 1) {
                    uint i = std::countr_zero(mask);
                    if ((have & roles[i].need) == roles[i].need)
                        possible |= 1u << i;
                }
            rows.masks[v] = possible;
        }
        for (int pass = 0; pass < 2; ++pass) {
#pragma omp for schedule(dynamic, 2048)
            for (uint v = 0; v < n; ++v) {
                auto choices = rows.masks[v];
                if (!choices) {
                    next[v] = 0;
                    continue;
                }
                std::array<uint, 17> supports{};
                for (uint c = 1; c <= types.maxWidth; ++c)
                    for (auto w : rows.neighbors(v, c))
                        supports[c] |= rows.masks[w];
                for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                    const auto &link = delta.links[p];
                    supports[types.code(0, 0, link.edge)] |= rows.masks[link.to];
                }
                for (uint mask = choices; mask; mask &= mask - 1) {
                    uint i = std::countr_zero(mask);
                    for (uint m = roles[i].adjacent; m; m &= m - 1) {
                        const uint j = std::countr_zero(m);
                        if (!(supports[roles[i].slot[j]] & (1u << j))) {
                            choices &= ~(1u << i);
                            break;
                        }
                    }
                }
                next[v] = choices;
                if (pass == 1)
                    for (uint m = choices; m; m &= m - 1)
                        conflicts[omp_get_thread_num()][std::countr_zero(m)] |= choices;
            }
#pragma omp single
            rows.masks.swap(next);
        }
    }
    for (uint m = types.all; m; m &= m - 1) {
        const uint i = std::countr_zero(m);
        if (!std::has_single_bit(roles[i].adjacent))
            continue;
        const uint parent = std::countr_zero(roles[i].adjacent);
        for (uint k = types.all; k; k &= k - 1) {
            const uint j = std::countr_zero(k);
            if (roles[j].adjacent == roles[i].adjacent &&
                roles[j].slot[parent] == roles[i].slot[parent])
                types.siblings[i] |= 1u << j;
        }
    }
    for (auto &part : conflicts)
        for (uint i = 0; i < 32; ++i)
            types.conflict[i] |= part[i];
}

// A leaf can be counted once its parent and the other occurrences
// of its label are bound. Pair two leaves of the same label so that
// they can be counted together, subtracting shared candidates once.
// This transformation only applies to the grouped, single-edge-label DFS.
void orderLeaves(Plan &plan, const Graph &q, const std::vector<uint> &order) {
    std::vector<uint> core, leaves;
    for (uint i = 0; i < plan.size(); ++i) {
        if (i >= 2 && q.GetDegree(order[i]) == 1)
            leaves.push_back(i);
        else
            core.push_back(i);
    }
    if (leaves.size() < 2)
        return;
    std::stable_sort(leaves.begin(), leaves.end(),
                     [&](uint a, uint b) { return plan[a].label < plan[b].label; });
    struct Group {
        uint first, count;
        size_t depth;
    };
    std::vector<Group> groups;
    for (uint i = 0; i < leaves.size();) {
        uint end = i + 1;
        while (end < leaves.size() && plan[leaves[i]].label == plan[leaves[end]].label)
            ++end;
        // Any remaining same-label leaves are bound explicitly first.
        while (end - i > 2)
            core.push_back(leaves[i++]);
        groups.push_back({i, end - i, 2});
        i = end;
    }
    // No deferred leaf can be the parent of another vertex. Only
    // indices into the retained prefix are needed for back edges.
    std::array<uint, 32> index{};
    for (uint i = 0; i < core.size(); ++i)
        index[core[i]] = i;
    for (auto &g : groups) {
        for (uint i = 0; i < g.count; ++i) {
            const auto &leaf = plan[leaves[g.first + i]];
            g.depth = std::max<size_t>(g.depth, index[leaf.back[0].parent] + 1);
            for (size_t j = 0; j < core.size(); ++j)
                if (plan[core[j]].label == leaf.label)
                    g.depth = std::max(g.depth, j + 1);
        }
    }
    // Pop groups from the end of the plan in increasing dependency depth.
    std::sort(groups.begin(), groups.end(), [](auto a, auto b) { return a.depth > b.depth; });
    for (auto g : groups) {
        for (uint i = 0; i < g.count; ++i)
            core.push_back(leaves[g.first + i]);
        auto &last = plan[core.back()];
        last.factor_at = g.depth;
        last.paired = g.count == 2;
    }
    Plan sorted;
    sorted.reserve(plan.size());
    for (uint i : core) {
        auto &step = plan[i];
        for (auto &b : step.back)
            b.parent = index[b.parent];
        step.same.clear();
        for (uint k = 0; k < sorted.size(); ++k)
            if (sorted[k].label == step.label)
                step.same.push_back(k);
        sorted.push_back(std::move(step));
    }
    plan = std::move(sorted);
}


// Grouped, unlabelled plans only. At a fixed depth, the suffix can
// inspect the prefix through back edges and same-label exclusions. The
// anchor is fixed for this plan invocation, so it need not be in the key.
void prepareSuffixes(Plan &plan, bool noMasks, bool packThree) {
    // For a single-parent leaf, some excluded vertices are known
    // neighbours of its parent. Do not search the list again for these.
    // The anchor itself is not yet visible. A paired sibling is unbound.
    for (size_t i = 2; i < plan.size(); ++i) {
        auto &step = plan[i];
        if (step.back.size() != 1 || step.same.empty())
            continue;
        const uint parent = step.back.front().parent;
        auto known = [&](uint k) {
            if ((parent < 2 && k < 2) || (step.paired && k + 1 == i))
                return false;
            const auto &back = plan[std::max(parent, k)].back;
            return std::any_of(back.begin(), back.end(), [&](auto b) {
                return b.parent == std::min(parent, k);
            });
        };
        auto it = std::partition(step.same.begin(), step.same.end(), known);
        step.boundNeighbors = it - step.same.begin();
    }
    size_t end = plan.size();
    for (size_t d = 2; d < end; ++d) {
        auto &step = plan[d];
        step.simple = noMasks && step.back.size() == 1;
        // Mirror extend's leaf factoring before memoizing the remainder.
        while (plan[end - 1].factor_at == d) {
            auto &last = plan[end - 1];
            const size_t n = end - (last.paired ? 2 : 1);
            // Pair counts depend only on both parents and exclusions in
            // the bound prefix. The anchor is constant during this search.
            uint32_t mask = 0;
            for (size_t j = n; j < end; ++j) {
                uint parent = plan[j].back.front().parent;
                if (parent >= 2)
                    mask |= 1u << parent;
                for (auto k : plan[j].same)
                    if (k >= 2 && k < d)
                        mask |= 1u << k;
            }
            // Cache the intersection only when a later exclusion
            // can change while both parent rows stay fixed.
            if (last.paired && !plan[n].same.empty())
                last.reusePair = std::max(last.back.front().parent, plan[n].back.front().parent) + 1 < d;
            // A single leaf with no unknown exclusion is cheaper to
            // count directly than to probe the memo table.
            if ((last.paired || last.same.size() > last.boundNeighbors) &&
                std::popcount(mask) <= 2 && d > 2u + std::popcount(mask)) {
                last.leafA = mask ? std::countr_zero(mask) : 1;
                last.leafB = mask ? 31 - std::countl_zero(mask) : 1;
            }
            end = n;
        }
        // Fold a pendant two-edge arm only if all remaining constraints
        // are independent of its intermediate vertex. Both sets of
        // exclusions must already be guaranteed neighbours.
        if (step.simple && end > d + 2 && step.same.size() == step.boundNeighbors) {
            const auto &child = plan[end - 1];
            if (child.factor_at == d + 1 && !child.paired && child.back.front().parent == d &&
                child.same.size() == child.boundNeighbors) {
                bool independent = true;
                for (size_t j = d + 1; j + 1 < end; ++j) {
                    for (auto b : plan[j].back)
                        if (b.parent == d)
                            independent = false;
                    for (uint k : plan[j].same)
                        if (k == d)
                            independent = false;
                }
                if (independent) {
                    step.keyA = Step::arm;
                    continue;
                }
            }
        }
        // A final multi-way intersection can repeatedly read the same
        // lists. Cache it for plans with neighbourhood masks. For a leaf
        // or a lighter plan, keep the direct count / scan.
        if (end <= d || (end == d + 1 && (noMasks || step.back.size() < 2)))
            continue;
        step.finish = step.simple && end == d + 2 && plan[d + 1].back.size() == 1;
        uint32_t deps = 0;
        auto include = [&](uint k) {
            if (k >= 2 && k < d)
                deps |= uint32_t{1} << k;
        };
        for (size_t v = d; v < end; ++v) {
            for (auto b : plan[v].back)
                include(b.parent);
            for (uint k : plan[v].same)
                include(k);
        }
        // Skip full prefixes. When three vertex IDs fit in the existing
        // two-word key, reserve the high bits for the middle vertex.
        const auto keys = std::popcount(deps);
        if (keys <= (packThree ? 3 : 2) && d > 2u + keys) {
            if (keys == 3)
                step.keyC = std::countr_zero(deps & (deps - 1));
            step.keyA = deps ? std::countr_zero(deps) : 1;
            step.keyB = deps ? 31 - std::countl_zero(deps) : 1;
        }
    }
}

// If removing an already bound separator splits the remaining query,
// finish a constrained component before opening a new one.
void closeComponents(const Graph &q, std::vector<uint> &order) {
    const size_t n = order.size();
    std::array<uint32_t, 32> adj{};
    uint32_t remaining = 0;
    for (uint u : order) {
        for (uint v : q.GetNeighbors(u))
            adj[u] |= uint32_t{1} << v;
        remaining |= uint32_t{1} << u;
    }
    for (size_t d = 0; d < n; ++d) {
        if (d >= 2) {
            uint32_t todo = remaining, best = 0;
            std::tuple<int, int, int> score{-1, 0, 0};
            while (todo) {
                uint32_t component = 0, boundary = 0, pending = todo & -todo;
                int constraints = 0;
                while (pending) {
                    auto u = std::countr_zero(pending);
                    component |= uint32_t{1} << u;
                    boundary |= adj[u] & ~remaining;
                    constraints += std::popcount(adj[u] & ~remaining);
                    pending = (pending | adj[u]) & remaining & ~component;
                }
                todo &= ~component;
                // Prefer several distinct bound vertices, then more edges
                // to the prefix, and finally the smaller component.
                auto priority = std::tuple{std::popcount(boundary), constraints, -std::popcount(component)};
                if (priority > score) {
                    score = priority;
                    best = component;
                }
            }
            int most = 0;
            size_t pick = d;
            for (size_t i = d; i < n; ++i) {
                const uint u = order[i];
                if ((best >> u) & 1) {
                    int edges = std::popcount(adj[u] & ~remaining);
                    if (edges > most) {
                        most = edges;
                        pick = i;
                    }
                }
            }
            std::rotate(order.begin() + d, order.begin() + pick, order.begin() + pick + 1);
        }
        remaining &= ~(uint32_t{1} << order[d]);
    }
}

// The remaining vertices must form one degree-two path. Its endpoints
// can touch the same prefix vertex (a ring through an articulation).
// Plans with leaves may have been reordered by orderLeaves, so skip them.
// Minimize the estimated number of distinct suffix keys over connected
// orders. Two variables remain dependent if a query edge or a possible
// injectivity conflict crosses the cut. A factored pendant group adds a
// clique on its parents and the core vertices excluded by its label.
void orderByWidth(const Graph &q, std::vector<uint> &order, uint keyLimit) {
    const uint n = order.size();
    if (n < 6 || n > 12)
        return;
    const uint anchor = (1u << order[0]) | (1u << order[1]);
    uint core = anchor;
    std::array<uint, 12> adj{}, deps{};
    std::array<uint, 16> same{}, leaves{}, parents{};
    for (uint u : order) {
        const uint l = q.vlabels_[u];
        if (l >= 16)
            return;
        for (auto v : q.GetNeighbors(u))
            adj[u] |= 1u << v;
        if (q.GetDegree(u) == 1 && !(anchor & (1u << u))) {
            if (++leaves[l] > 2)
                return;
            parents[l] |= adj[u];
        } else {
            core |= 1u << u;
            same[l] |= 1u << u;
        }
    }
    for (uint u : order) {
        deps[u] = adj[u] | same[q.vlabels_[u]];
        for (uint l = 0; l < parents.size(); ++l)
            if (parents[l] && ((parents[l] | same[l]) & (1u << u)))
                deps[u] |= parents[l] | same[l];
    }
    std::array<int, 4096> cost;
    std::array<uint8_t, 4096> take;
    const uint free = core ^ anchor;
    cost[core] = 0;
    if (!free)
        return;
    uint set = free;
    do {
        set = (set - 1) & free;
        uint mask = anchor | set;
        uint rem = core ^ mask;
        uint frontier = 0;
        for (uint m = rem; m; m &= m - 1)
            frontier |= deps[std::countr_zero(m)];
        uint keys = std::popcount(frontier & set);
        if (keys > keyLimit)
            keys = std::popcount(set);
        int best = std::numeric_limits<int>::max();
        for (uint v : order) {
            if (!(rem & (1u << v)) || !(adj[v] & mask))
                continue;
            const uint back = std::popcount(adj[v] & mask);
            const int weight = (1 << std::min(2 * keys, 18u));
            const int value = cost[mask | (1u << v)] + weight * (back > 1 ? 1 : 4);
            if (value < best) {
                best = value;
                take[mask] = v;
            }
        }
        cost[mask] = best;
    } while (set);
    auto before = order;
    size_t d = 2;
    for (uint m = anchor; m != core; m |= 1u << take[m])
        order[d++] = take[m];
    for (auto v : before)
        if (!(core & (1u << v)))
            order[d++] = v;
}

struct Tail {
    size_t start = 0;
    uint left = 0, right = 0;
    Directions labels;
};
Tail findTail(const Graph &q, const std::vector<uint> &order, size_t labelCount) {
    std::array<uint, 32> index{};
    uint n = order.size();
    for (uint i = 0; i < n; ++i) {
        if (q.GetVertexLabel(order[i]) >= labelCount)
            return {};
        index[order[i]] = i;
    }
    for (uint len = std::min(8u, n - 2); len >= 3; --len) {
        const uint d = n - len;
        Tail t{};
        for (uint i = d; i < n; ++i) {
            uint at = order[i];
            if (q.GetDegree(at) != 2)
                continue;
            for (uint prev : q.GetNeighbors(at)) {
                if (index[prev] >= d)
                    continue;
                uint v = at, u = prev;
                uint k = 0;
                while (k < len && index[v] >= d && q.GetDegree(v) == 2) {
                    t.labels.fwd[k] = t.labels.rev[len - 1 - k] = q.GetVertexLabel(v);
                    const auto &ns = q.GetNeighbors(v);
                    uint next = ns[ns[0] == u];
                    u = v;
                    v = next;
                    ++k;
                }
                if (k == len && index[v] < d) {
                    t.start = d;
                    t.left = index[prev];
                    t.right = index[v];
                    return t;
                }
            }
        }
    }
    return {};
}

// Share only work from a single frozen update. All participants finish
// before its owner advances the incoming heads or applies a leaf factor.
struct Branches {
    std::span<const Step> plan;
    size_t depth;
    unsigned level;
    Required pivot;
    std::span<const uint> candidates;
    Path path;
    const Tail *tail;
    uint *head;
    size_t ownerNode;
    alignas(64) std::atomic<size_t> next{0};
    size_t helpers = 0, sum = 0, stolen = 0;
    size_t grain = 1, fanout = 1;
    std::condition_variable joined{};
};

struct alignas(64) Helpers {
    std::mutex lock;
    std::condition_variable changed;
    Branches *offer = nullptr;
    int idle = 0;
    size_t remoteCandidates = 0, remoteBorrows = 0;
    std::atomic<bool> available{false};
    size_t splits = 0, stolen = 0, shared = 0;
    size_t nested = 0, nestedCandidates = 0, relayed = 0;
    unsigned maxLevel = 0;

    // Called under lock. Once the range has been drained another owner
    // can publish, even while the last branches are still being searched.
    void withdraw(Branches &job) {
        if (offer == &job) {
            offer = nullptr;
            available.store(idle > 0, std::memory_order_relaxed);
        }
    }
};

// A borrowed subtree refers to the owner's private head array. Keep that
// handoff local. Whole chunks can still migrate after local queues drain.
struct Domains {
    std::vector<unsigned> ids;
    std::vector<Helpers> pools;
    alignas(64) std::atomic<int> arrived{0};

    explicit Domains(std::vector<unsigned> nodes)
        : ids(uniqueNodes(std::move(nodes))), pools(ids.size()) {}
    static std::vector<unsigned> uniqueNodes(std::vector<unsigned> ids) {
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        return ids;
    }
    size_t index(unsigned node) const {
        auto it = std::find(ids.begin(), ids.end(), node);
        return it == ids.end() ? 0 : it - ids.begin();
    }
    void arrive(int team, int threshold) {
        // Only the write threshold and final arrival require global wakes.
        // Acquire each wait mutex separately to avoid missing either signal.
        const int n = 1 + arrived.fetch_add(1);
        if (n == threshold || n == team)
            for (auto &p : pools) {
                {
                    std::lock_guard guard(p.lock);
                    if (!p.idle)
                        continue;
                }
                p.changed.notify_all();
            }
    }
};

// Estimate reuse from the leaf runs requested across anchor plans. For
// each parent label project at most one run onto a word per vertex and
// node. Never copy the target array or mutable prefix state.
struct LeafIndex {
    std::array<uint, 16> hot{};
    std::vector<std::unique_ptr<uint[]>> copies;
    bool requested = false;
    std::vector<unsigned> ids;
    std::vector<const uint *> sources;

    void prepare(std::vector<Plan> &plans, const Rows &rows) {
        // Bound the optional allocation to 8 MiB per node and 32 MiB total.
        if (!rows.vertices || rows.vertices > (1u << 21))
            return;
        unsigned freq[16][16]{};
        unsigned peak = 0, deep = 0;
        for (const auto &plan : plans) {
            for (size_t j = 2; j < plan.size(); ++j) {
                const auto &x = plan[j];
                if (x.back.size() != 1 || x.label >= rows.stride - 1 || x.paired ||
                    x.same.size() != x.boundNeighbors + 1u ||
                    (!x.factor_at && j + 1 < plan.size()))
                    continue;
                const uint l = plan[x.back.front().parent].label;
                if (l < 16) {
                    // Early leaf factors can be evaluated only a few
                    // times even when present in many anchor plans.
                    deep += (x.factor_at ? x.factor_at : j) >= 6;
                    const auto n = ++freq[l][x.label];
                    if (n > freq[l][hot[l]])
                        hot[l] = x.label;
                    peak = std::max(peak, n);
                }
            }
        }
        // An isolated leaf lookup rarely repays first touch. Require
        // repeated runs, including at least one used in four plans.
        if (peak < 4 || deep < 2)
            return;
        for (auto &plan : plans)
            for (auto &x : plan)
                if (x.back.size() == 1) {
                    const auto l = plan[x.back.front().parent].label;
                    x.localLeaf = l < 16 && x.label == hot[l] && freq[l][hot[l]] >= 2;
                }
        for (uint l = 0; l < hot.size(); ++l)
            if (freq[l][hot[l]] < 2)
                hot[l] = Delta::none;
        requested = true;
    }

    // Run once, after the team has reported its actual NUMA nodes.
    void allocate(const Rows &rows, std::vector<unsigned> nodes, size_t active) {
        nodes.resize(active);
        ids = Domains::uniqueNodes(std::move(nodes));
        if (ids.size() > (1u << 23) / rows.vertices)
            return;
        copies.resize(ids.size());
        sources.resize(rows.blocks.size());
        for (auto &ptr : copies) {
            ptr.reset(new (std::nothrow) uint[rows.vertices]);
            if (!ptr) {
                copies.clear();
                return;
            }
        }
    }

    // Each block has one packing worker. Fill its local replica directly
    // while the packed offsets and targets are hot. No staging allocation.
    void finishBlock(const Rows &rows, size_t k, unsigned node) {
        if (copies.empty())
            return;
        const size_t end = std::min(rows.vertices, (k + 1) * Rows::span);
        auto *dst = copies[std::find(ids.begin(), ids.end(), node) - ids.begin()].get();
        sources[k] = dst;
        for (size_t v = k * Rows::span; v < end; ++v) {
            dst[v] = 0;
            // Sparse vertex IDs leave NOT_EXIST holes in the label array.
            const uint parent = rows.labels[v];
            if (parent >= hot.size() || (rows.skipOther && parent == rows.stride - 2))
                continue;
            const uint label = hot[parent];
            if (label == Delta::none)
                continue;
            const auto list = rows.neighbors(v, label);
            // Upper 16 bits: static cardinality (65535 means fallback).
            // Lower 16 bits: a one-sided membership filter.
            uint bits = 0;
            for (uint w : list)
                bits |= 1u << (w & 15);
            dst[v] = bits | (std::min<size_t>(65535, list.size()) << 16);
        }
    }

    // The Delta build barrier publishes a complete source for every
    // block. Each local worker pulls only blocks built on other nodes.
    void populate(const Rows &rows, const Domains &domains,
                  const std::vector<unsigned> &nodes, size_t tid) {
        const auto id = nodes[tid];
        auto *dst = copies[domains.index(id)].get();
        const size_t rank = std::count(nodes.begin(), nodes.begin() + tid, id);
        const size_t n = std::count(nodes.begin(), nodes.end(), id);
        for (size_t k = rank; k < sources.size(); k += n) {
            if (sources[k] == dst)
                continue;
            const size_t start = k * Rows::span;
            const size_t count = std::min(Rows::span, rows.vertices - start);
            std::copy_n(sources[k] + start, count, dst + start);
        }
    }
};

// Borrow the packed adjacency for one probe. Keep its immutable pointers
// and layout next to the DFS state. The owner outlives all borrowers.
struct ReadRows {
    const EdgeRuns *const runs;
    const uint *const labels;
    const size_t stride;
    const uint *const offsets, *const targets, *const edge_labels;
    const uint32_t *const masks;
    const bool by_label;
    bool grouped() const { return by_label; }
    explicit ReadRows(const Rows &r)
        : runs(r.runs), labels(r.labels.data()), stride(r.stride), offsets(r.offsets.get()), targets(r.targets.get()),
          edge_labels(r.edge_labels.get()), masks(r.masks.get()), by_label(r.grouped()) {}
    std::span<const uint> neighbors(uint v, uint label) const {
        auto off = offsets + stride * v + label;
        return {targets + off[0], off[1] - off[0]};
    }
    std::span<const uint> range(uint v, uint label) const {
        if (!grouped())
            label = 0;
        if (label >= stride - 1)
            return {};
        return neighbors(v, label);
    }
    std::span<const uint> candidates(uint v, uint label, uint edge) const {
        return runs ? neighbors(v, runs->code(labels[v], label, edge)) : range(v, label);
    }
    // ptr always refers to an element of a range returned above.
    uint edgeLabel(const uint *ptr) const { return edge_labels ? edge_labels[ptr - targets] : 0; }
};

// The same query can benefit from different orders at different anchors.
// Each sample is a real search on a previously unclaimed update. Only
// the scheduling hint is shared. Counters never publish graph data.
struct alignas(64) Trial {
    std::atomic<uint> issued{0}, done{0};
    std::atomic<uint64_t> sum[2]{};
    std::atomic<int> choice{-1};
    // Alternate 64 observations per order. Square-root time limits
    // the influence of one preemption, and close calls retain the
    // original order. A slow observer cannot block another worker.
    static constexpr unsigned samples = 128;

    // For paired trials we compare both kernels on exactly the
    // same prefix. A pair has one owner, and only one count is credited.
    static constexpr unsigned pairs = 64;
    std::atomic<bool> mismatch{false};
    std::atomic<uint> fallback{0};

    template<class Run>
    void paired(size_t &total, size_t cap, Run run) {
        constexpr auto relaxed = std::memory_order_relaxed;
        const auto saved = total;
        auto useChosen = [&](bool second) {
            if (!run(second, false)) {
                // A data-dependent fanout exceeded the speculative budget.
                // All path and tally state is private. Replay heads are unchanged.
                total = saved;
                choice.store(0, relaxed);
                fallback.fetch_add(1, relaxed);
                run(false, false);
            }
        };
        int pick = choice.load(relaxed);
        if (pick >= 0)
            return useChosen(pick != 0);
        // Do not keep issuing tickets behind a slow training observation.
        if (issued.load(relaxed) >= pairs)
            return useChosen(false);
        const uint k = issued.fetch_add(1, relaxed);
        if (k >= pairs)
            return useChosen(false);
        size_t first = 0;
        for (uint pass = 0; pass < 2; ++pass) {
            // Alternate the first kernel to balance cold-row effects.
            const uint side = (k ^ pass) & 1;
            total = saved;
            const auto begin = Clock::now();
            const bool finished = run(side != 0, true);
            const auto elapsed = Clock::now() - begin;
            if (!finished) {
                choice.store(0, relaxed);
                fallback.fetch_add(1, relaxed);
                if (pass)
                    total = first;
                else {
                    total = saved;
                    run(false, false);
                }
                return;
            }
            if (!pass)
                first = total;
            else if (first != total)
                mismatch.store(true, relaxed);
            if (total == cap) {
                // A truncated tree is not representative of the full cost.
                choice.store(0, relaxed);
                return;
            }
            const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
            const auto cost = std::sqrt(std::clamp<int64_t>(ns, 0, 1000000));
            sum[side].fetch_add(static_cast<uint64_t>(cost), relaxed);
        }
        // Only complete pairs vote. A truncated pair pins the default
        // and keeps this counter below the publication threshold.
        if (done.fetch_add(1, std::memory_order_acq_rel) + 1 == pairs)
            choice.store(sum[1].load(relaxed) * 11 < sum[0].load(relaxed) * 10, relaxed);
    }
};

// Necessary support over the base graph plus all classified insertions.
// A role bit is a negative filter only. Positive candidates still use
// the exact immutable rows and the currently replayed heads.
struct Support {
    uint byLabel[16]{}, need[32]{};
    std::unique_ptr<uint[]> roles;

    void prepare(const Graph &query, size_t vertices) {
        for (uint i = 0; i < query.NumVertices(); ++i)
            if (query.vlabels_[i] >= 16)
                return;
        roles.reset(new uint[vertices]);
        for (uint i = 0; i < query.NumVertices(); ++i) {
            byLabel[query.vlabels_[i]] |= 1u << i;
            for (uint j : query.GetNeighbors(i)) {
                auto bit = 1u << query.vlabels_[j];
                need[i] |= bit | ((need[i] & bit) << 16);
            }
        }
    }
    void finish(uint v, const Rows &rows, const Delta &delta) const {
        // Sparse IDs can leave holes in the vertex label array.
        const auto label = rows.labels[v];
        if (label >= 16) {
            roles[v] = 0;
            return;
        }
        auto have = roles[v], choices = byLabel[label];
        for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
            auto bit = 1u << delta.links[p].label;
            have |= bit | ((have & bit) << 16);
        }
        for (auto m = choices; m; m &= m - 1) {
            uint i = std::countr_zero(m);
            if ((have & need[i]) != need[i])
                choices ^= 1u << i;
        }
        roles[v] = choices;
    }
};

struct Probe {
    const uint *support = nullptr;
    Helpers *pool = nullptr;
    size_t home = 0;
    unsigned level = 0;
    bool borrower = false;
    size_t work = 0;
    // Soft local work limit for the alternative during calibration.
    // An aborted tally is discarded before crediting this anchor.
    size_t allowance = SIZE_MAX;
    ReadRows rows;
    const std::vector<Plan> &plans;
    const size_t cap;
    const std::vector<Directions> &routes;
    static constexpr uint none = Delta::none;
    struct Heads {
        uint *data;
        const uint *slots;
        uint &operator[](uint v) const { return data[slots ? slots[v] + 1u : v]; }
        const uint *address(uint v) const { return (slots ? slots : data) + v; }
    } head;
    const Delta::Link *links;
    const Delta::Run *runs;
    Path path{};
    const Tail *tails = nullptr;
    const Tail *tail = nullptr;
    size_t prefix = 0;
    size_t total = 0;
    Probe(const Rows &rows, const std::vector<Plan> &plans, size_t cap,
          const std::vector<Directions> &routes, const Delta &delta, uint *heads)
        : rows(rows), plans(plans), cap(cap), routes(routes), head{heads, delta.sparse ? delta.scratch.get() : nullptr}, links(delta.links.get()), runs(delta.runs.get()) {
        if (!routes.empty())
            table.reset(new Entry[65536]);
    }
    void advance(size_t i) {
        uint p = 2 * i;
        head[links[p + 1].to] = p;
        head[links[p].to] = p + 1;
    }
    // Any cached membership belongs to one frozen update. Clear the
    // keys before changing the incoming heads, retaining only capacity.
    // A busy hub otherwise pays for a linked-list walk for each back edge.
    // Cache up to 16 (vertex, label) lists per probe, for unlabelled
    // edges only. Larger lists use the usual sorted lookup and link scan.
    struct Hub {
        uint vertex = none, label = 0;
        size_t count = 0;
        std::vector<uint> slots;
        size_t home(uint w) const {
            return (uint64_t(w) * 11400714819323198485ull) >> (64 - std::countr_zero(slots.size()));
        }
    };
    mutable std::array<Hub, 16> hubs;
    mutable bool cached = false;
    void resetHubs() {
        if (havePairs) {
            for (auto &p : overlaps)
                p.a = none;
            havePairs = false;
        }
        if (cached) {
            for (auto &h : hubs)
                h.vertex = none;
            cached = false;
        }
    }
    bool inHub(uint u, uint v, uint label) const {
        auto &h = hubs[(u + 5 * label) % hubs.size()];
        if (h.vertex != u || h.label != label) {
            const auto *off = rows.offsets + u * rows.stride + label;
            size_t n = off[1] - off[0];
            for (uint p = head[u]; p != none; p = links[p].next)
                n += links[p].label == label;
            if (n > 32768) {
                auto list = rows.range(u, label);
                if (std::binary_search(list.begin(), list.end(), v))
                    return true;
                for (uint p = head[u]; p != none; p = links[p].next)
                    if (links[p].to == v)
                        return true;
                return false;
            }
            h.slots.assign(std::bit_ceil(2 * n), none);
            auto add = [&](uint w) {
                size_t i = h.home(w);
                while (h.slots[i] != none)
                    i = (i + 1) & (h.slots.size() - 1);
                h.slots[i] = w;
            };
            for (uint i = off[0]; i < off[1]; ++i)
                add(rows.targets[i]);
            for (uint p = head[u]; p != none; p = links[p].next)
                if (links[p].label == label)
                    add(links[p].to);
            h.count = n;
            h.label = label;
            h.vertex = u;
            cached = true;
        }
        size_t i = h.home(v);
        while (h.slots[i] != none) {
            if (h.slots[i] == v)
                return true;
            i = (i + 1) & (h.slots.size() - 1);
        }
        return false;
    }
    bool has(uint u, uint v, uint l, uint label) const {
        auto list = rows.candidates(u, label, l);
        if (list.size() >= 16 && work >= 128 && list.size() <= 32768 && rows.grouped() && !rows.edge_labels)
            return l == 0 && inHub(u, v, label);
        if (list.size() <= 12) {
            for (const uint &w : list)
                if (w == v)
                    return rows.edgeLabel(&w) == l;
        } else {
            auto it = std::lower_bound(list.begin(), list.end(), v);
            if (it != list.end() && *it == v)
                return rows.edgeLabel(&*it) == l;
        }
        for (uint p = head[u]; p != none; p = links[p].next)
            if (links[p].to == v)
                return links[p].edge == l;
        return false;
    }
    const uint *projected = nullptr;
    // The index summarizes static neighbours only. A clear bit proves
    // absence. On collisions, saturated counts or multiple exclusions
    // use the original exact test. Always inspect the visible links.
    size_t leaf(const Step &step, size_t d) const {
        const uint u = path[step.back.front().parent];
        auto unknown = std::span<const uint>(step.same).subspan(step.boundNeighbors);
        if (step.localLeaf && projected) {
            const uint info = projected[u];
            if ((info >> 16) != 65535 && (unknown.empty() ||
                (unknown.size() == 1 && unknown.front() < d &&
                 !(info & (1u << (path[unknown.front()] & 15)))))) {
                size_t n = info >> 16;
                for (uint p = head[u]; p != none; p = links[p].next)
                    n += links[p].label == step.label && (unknown.empty() || links[p].to != path[unknown.front()]);
                return n - step.boundNeighbors;
            }
        }
        auto list = rows.range(u, step.label);
        size_t count = list.size();
        if (unknown.empty() && head[u] == none)
            return count - step.boundNeighbors;
        // The last member of a paired group has an unbound sibling.
        // Only a bound exclusion can remove a candidate here.
        if (unknown.size() == 1 && unknown.front() < d && count <= 12) {
            const uint excluded = path[unknown.front()];
            for (uint w : list)
                count -= w == excluded;
            for (uint p = head[u]; p != none; p = links[p].next)
                count += links[p].label == step.label && links[p].to != excluded;
            return count - step.boundNeighbors;
        }
        // Bound path vertices are distinct, so each candidate can be
        // excluded at most once. Do not inspect a still-unbound sibling.
        if (unknown.size() == 2 && unknown[0] < d && unknown[1] < d && count <= 12) {
            const uint x = path[unknown[0]], y = path[unknown[1]];
            for (uint w : list)
                count -= (w == x) | (w == y);
            for (uint p = head[u]; p != none; p = links[p].next)
                count += links[p].label == step.label && links[p].to != x && links[p].to != y;
            return count - step.boundNeighbors;
        }
        // Avoid constructing hash tables on medium rows just to count.
        // Reuse the exact size and membership of a hub under this
        // frozen prefix, even when no exclusion has to be tested.
        if (list.size() >= 64 && work >= 128 && list.size() <= 32768) {
            auto &h = hubs[(u + 5 * step.label) % hubs.size()];
            if (h.vertex != u || h.label != step.label)
                inHub(u, u, step.label); // populate, unless the merged row is too large
            if (h.vertex == u && h.label == step.label) {
                size_t n = h.count - step.boundNeighbors;
                for (uint k : unknown)
                    if (k < d)
                        n -= inHub(u, path[k], step.label);
                return n;
            }
        }
        for (uint k : unknown)
            if (k < d)
                count -= list.size() <= 12
                    ? std::find(list.begin(), list.end(), path[k]) != list.end()
                    : std::binary_search(list.begin(), list.end(), path[k]);
        for (uint p = head[u]; p != none; p = links[p].next)
            if (links[p].label == step.label) {
                bool unused = true;
                for (uint k : unknown)
                    if (k < d && path[k] == links[p].to)
                        unused = false;
                count += unused;
            }
        return count - step.boundNeighbors;
    }
    struct Overlap {
        uint a = none, b, label, na, nb, both;
    };
    mutable std::array<Overlap, 32> overlaps;
    mutable bool havePairs = false;
    size_t pairCount(const Step &x, const Step &y, size_t d) const {
        uint u = path[x.back.front().parent], v = path[y.back.front().parent];
        if (u == v) {
            const size_t n = leaf(x, d);
            return n ? std::min<uint64_t>(cap, uint64_t(n) * (n - 1)) : 0;
        }
        auto a = rows.range(u, x.label), b = rows.range(v, x.label);
        if (a.size() > b.size()) {
            std::swap(u, v);
            std::swap(a, b);
        }
        if (a.empty() && head[u] == none)
            return 0;
        // Multiple branches can reuse the unfiltered intersection. Only
        // cache it within this frozen update. Subtract each bound vertex
        // from both sets and, if present in both, from the intersection.
        if (y.reusePair && b.size() >= 4 && work >= 128) {
            auto &r = overlaps[(31 * u + 7 * v + x.label) % overlaps.size()];
            if (r.a != u || r.b != v || r.label != x.label) {
                uint na = a.size(), nb = b.size(), both = 0;
                for (uint w : a)
                    both += has(v, w, 0, x.label);
                for (uint p = head[u]; p != none; p = links[p].next)
                    if (links[p].label == x.label) {
                        ++na;
                        both += has(v, links[p].to, 0, x.label);
                    }
                for (uint p = head[v]; p != none; p = links[p].next)
                    nb += links[p].label == x.label;
                r = {u, v, x.label, na, nb, both};
                havePairs = true;
            }
            uint na = r.na, nb = r.nb, common = r.both;
            for (uint k : x.same) {
                const bool l = has(u, path[k], 0, x.label);
                const bool h = has(v, path[k], 0, x.label);
                na -= l;
                nb -= h;
                common -= l && h;
            }
            return std::min<uint64_t>(cap, uint64_t(na) * nb - common);
        }
        auto allowed = [&](uint w) {
            for (uint k : x.same)
                if (path[k] == w)
                    return false;
            return true;
        };
        auto members = [&](auto list, uint z, auto fn) {
            for (uint w : list)
                if (allowed(w))
                    fn(w);
            for (uint p = head[z]; p != none; p = links[p].next)
                if (links[p].label == x.label && allowed(links[p].to))
                    fn(links[p].to);
        };
        // Each admissible smaller-side candidate contributes |B| minus
        // its own membership in B. Resolve the second range only once.
        if (b.size() <= 12) {
            size_t nb = 0, na = 0, common = 0;
            members(b, v, [&](uint) { ++nb; });
            if (!nb)
                return 0;
            members(a, u, [&](uint w) {
                ++na;
                for (uint z : b)
                    common += w == z;
                for (uint p = head[v]; p != none; p = links[p].next)
                    common += w == links[p].to;
            });
            return std::min<uint64_t>(cap, uint64_t(na) * nb - common);
        }
        size_t nb = leaf(v == path[y.back.front().parent] ? y : x, d);
        if (!nb)
            return 0;
        uint64_t pairs = 0;
        members(a, u, [&](uint w) { pairs += nb - has(v, w, 0, x.label); });
        return std::min<uint64_t>(cap, pairs);
    }
    // One private table per worker. A fresh anchor, orientation or
    // borrowed range invalidates all entries before the first lookup.
    struct Memo { uint a, b; size_t count; };
    static constexpr size_t memoSize = 8192;
    std::array<Memo, memoSize> memo;
    std::array<uint8_t, memoSize> depths;
    // Avoid clearing the full table for small searches. On growth, old
    // entries remain valid (full key checked), but may become misses.
    size_t validSlots = 0;
    size_t cacheSlot(uint x, uint y, size_t tag) {
        if (!validSlots) {
            validSlots = memoSize / 4;
            std::fill_n(depths.begin(), validSlots, 0);
        }
        if (validSlots < memoSize && work >= memoSize) {
            std::fill(depths.begin() + validSlots, depths.end(), 0);
            validSlots = memoSize;
        }
        return (x * 337u + y * 38u + tag * 71u) & (validSlots - 1);
    }
    void factorLeaves(std::span<const Step> plan, size_t d) {
        const auto &last = plan.back();
        const size_t n = plan.size() - (last.paired ? 2 : 1);
        if (!last.paired && d == n && !last.leafA) {
            total += std::min(leaf(last, d), cap - total);
            return;
        }
        auto calc = [&] { return last.paired ? pairCount(plan[n], last, d) : leaf(last, d); };
        size_t factor;
        if (last.leafA && work >= 128) {
            const uint x = path[last.leafA], y = path[last.leafB];
            // A truncated plan ends in one such leaf group. Separate
            // its cache tag from all ordinary suffix depths (at most 31).
            const auto id = plan.size() + 32;
            const size_t i = cacheSlot(x, y, id);
            if (depths[i] == id && memo[i].a == x && memo[i].b == y)
                factor = memo[i].count;
            else {
                factor = calc();
                memo[i] = {x, y, factor};
                depths[i] = id;
            }
        } else
            factor = calc();
        if (!factor)
            return;
        if (d == n) {
            total += std::min(factor, cap - total);
            return;
        }
        const size_t before = total;
        extend(plan.first(n), d);
        const size_t added = total - before;
        total = added > (cap - before) / factor ? cap : before + added * factor;
    }
    // Under one frozen prefix, cache the sum of child degrees before
    // path exclusions. The tag separates it from suffix and leaf counts.
    void foldArm(std::span<const Step> plan, size_t d) {
        const auto &step = plan[d];
        const auto &child = plan.back();
        const uint u = path[step.back.front().parent];
        const size_t tag = d + 65;
        const size_t i = cacheSlot(u, u, tag);
        auto degree = [&](uint v) {
            size_t n = rows.range(v, child.label).size();
            for (uint p = head[v]; p != none; p = links[p].next)
                n += links[p].label == child.label;
            return n;
        };
        if (depths[i] != tag || memo[i].a != u) {
            auto list = rows.range(u, step.label);
            uint n = list.size();
            size_t sum = 0;
            for (uint w : list)
                sum += degree(w);
            for (uint p = head[u]; p != none; p = links[p].next)
                if (links[p].label == step.label) {
                    ++n;
                    sum += degree(links[p].to);
                }
            memo[i] = {u, n, sum};
            depths[i] = tag;
        }
        // Remove excluded intermediates first. Only eligible intermediates
        // are guaranteed to have every required child neighbour.
        size_t factor = memo[i].count;
        for (uint k : step.same)
            factor -= degree(path[k]);
        factor -= (memo[i].b - step.same.size()) * child.boundNeighbors;
        if (!factor)
            return;
        const size_t before = total;
        extend(plan.first(plan.size() - 1), d + 1);
        const size_t added = total - before;
        total = added > (cap - before) / factor ? cap : before + added * factor;
    }
    void extend(std::span<const Step> plan, size_t d) {
        if (work > allowance) [[unlikely]] {
            total = cap;
            return;
        }
        if (plan.back().factor_at == d && rows.grouped() && !rows.edge_labels)
            return factorLeaves(plan, d);
        const Step &step = plan[d];
        if (step.keyA && work >= 128) {
            if (step.keyA == Step::arm)
                return foldArm(plan, d);
            uint x = path[step.keyA], y = path[step.keyB];
            if (step.keyC) {
                const uint z = path[step.keyC];
                // Mix z into the low hash bits as well. Recovering z from
                // the high bits makes this XOR reversible, even for z == 0.
                x ^= z;
                x |= z << 21;
                y |= (z >> 11) << 21;
            }
            const size_t i = cacheSlot(x, y, d);
            if (depths[i] == d && memo[i].a == x && memo[i].b == y) {
                total += std::min(cap - total, memo[i].count);
                return;
            }
            const size_t before = total;
            expand(plan, d);
            // A capped traversal may have skipped siblings.
            if (total < cap) {
                memo[i] = {x, y, total - before};
                depths[i] = d;
            }
            return;
        }
        expand(plan, d);
    }

    void expand(std::span<const Step> plan, size_t d) {
        // The suffix key includes both bound endpoints (or fixed anchors).
        // All other prefix vertices excluded by the path join can only
        // conflict with a same-label vertex, already included in the key.
        if (tail && tail->start == d &&
            joinPath<true>(plan.size() - d, tail->labels, path[tail->left], path[tail->right], d))
            return;
        const Step &step = plan[d];
        if (step.simple) {
            if (d + 1 == plan.size()) {
                total += std::min(leaf(step, d), cap - total);
                return;
            }
            const auto pivot = step.back.front();
            const uint u = path[pivot.parent];
            auto candidates = rows.range(u, step.label);
            work += 1 + candidates.size();
            // When every excluded leaf is already a required neighbour,
            // the remaining count needs only degrees and visible links.
            const auto &child = plan.back();
            if (step.finish && child.boundNeighbors == child.same.size() &&
                child.back.front().parent == d && child.label < rows.stride - 1) {
                auto add = [&](uint v) {
                    for (uint k : step.same)
                        if (path[k] == v)
                            return;
                    const auto off = rows.offsets + rows.stride * v + child.label;
                    size_t count = off[1] - off[0];
                    for (uint p = head[v]; p != none; p = links[p].next)
                        count += links[p].label == child.label;
                    total += std::min(cap - total, count - child.boundNeighbors);
                };
                for (uint v : candidates) {
                    add(v);
                    if (total >= cap)
                        return;
                }
                for (uint p = head[u]; p != none; p = links[p].next) {
                    if (links[p].label == step.label)
                        add(links[p].to);
                    if (total >= cap)
                        return;
                }
                return;
            }
            scan<true>(plan, d, pivot, candidates, head[u]);
            return;
        }
        auto pivot = step.back.front();
        auto candidates = rows.candidates(path[pivot.parent], step.label, pivot.edge);
        if (candidates.empty() && head[path[pivot.parent]] == none)
            return;
        // Reuse both ranges when closing a cycle. On masked plans keep
        // the general scan for earlier steps so it can apply fits() and
        // donate work. Descendants can always donate independently.
        if (step.back.size() == 2 && (d + 2 >= plan.size() || !rows.masks) &&
            rows.grouped() && !rows.edge_labels) {
            uint u = path[pivot.parent], v = path[step.back[1].parent];
            auto other = rows.range(v, step.label);
            if (other.empty() && head[v] == none)
                return;
            if (other.size() < candidates.size()) {
                std::swap(u, v);
                std::swap(candidates, other);
            }
            work += 1 + candidates.size();
            auto present = [&](uint w) {
                if (other.size() >= 16 && work >= 128 && other.size() <= 32768)
                    return inHub(v, w, step.label);
                if (other.size() <= 12 ? std::find(other.begin(), other.end(), w) != other.end()
                                       : std::binary_search(other.begin(), other.end(), w))
                    return true;
                for (uint p = head[v]; p != none; p = links[p].next)
                    if (links[p].to == w)
                        return true;
                return false;
            };
            auto visit = [&](uint w) {
                for (uint k : step.same)
                    if (path[k] == w)
                        return;
                if (!present(w))
                    return;
                if (d + 1 == plan.size())
                    ++total;
                else {
                    path[d] = w;
                    extend(plan, d + 1);
                }
            };
            for (uint w : candidates) {
                visit(w);
                if (total >= cap)
                    return;
            }
            for (uint p = head[u]; p != none; p = links[p].next) {
                if (links[p].label == step.label)
                    visit(links[p].to);
                if (total >= cap)
                    return;
            }
            return;
        }
        for (size_t i = 1; i < step.back.size(); ++i) {
            auto b = step.back[i];
            auto alt = rows.candidates(path[b.parent], step.label, b.edge);
            if (alt.empty() && head[path[b.parent]] == none)
                return;
            if (alt.size() < candidates.size()) {
                pivot = b;
                candidates = alt;
            }
        }
        if (d + 1 == plan.size() && step.back.size() == 1 && rows.grouped() && !rows.edge_labels) {
            total += std::min(leaf(step, d), cap - total);
            return;
        }
        work += 1 + candidates.size();
        scan(plan, d, pivot, candidates, head[path[pivot.parent]]);
    }

    template<bool Simple = false>
    void scan(std::span<const Step> plan, size_t d, Required pivot,
              std::span<const uint> candidates, uint first) {
        const Step &step = plan[d];
        auto try_one = [&](uint v) {
            if (support && !(support[v] & step.role))
                return;
            if (!Simple && step.need && rows.masks && !fits(v, step.need))
                return;
            for (uint k : step.same)
                if (path[k] == v)
                    return;
            if constexpr (!Simple) {
                for (auto b : step.back)
                    if (b.parent != pivot.parent && !has(path[b.parent], v, b.edge, step.label))
                        return;
            }
            if (!Simple && d + 1 == plan.size())
                ++total;
            else {
                path[d] = v;
                if (Simple && step.finish)
                    total += std::min(leaf(plan.back(), d + 1), cap - total);
                else
                    extend(plan, d + 1);
            }
        };
        auto visit = [&](const uint &v) {
            if (Simple || (rows.edgeLabel(&v) == pivot.edge &&
                (rows.grouped() || rows.labels[v] == step.label)))
                try_one(v);
        };
        // A final child of this candidate will read its offsets and
        // delta head. Issue those loads while scanning the preceding batch.
#if defined(__GNUC__) || defined(__clang__)
        if constexpr (Simple) {
            if (step.finish && candidates.size() >= 16 && plan.back().back.front().parent == d) {
                while (candidates.size() >= 16) {
                    for (uint w : candidates.subspan(8, 8)) {
                        __builtin_prefetch(rows.offsets + rows.stride * w);
                        __builtin_prefetch(head.address(w));
                    }
                    for (const uint &v : candidates.first(8)) {
                        visit(v);
                        if (total >= cap)
                            return;
                    }
                    candidates = candidates.subspan(8);
                }
            }
        }
#endif
        // Sample work below this prefix in batches. Leave cheap nodes
        // serial and keep incremental links exclusively on the owner.
        if (d + 2 < plan.size() && candidates.size() >= 12) {
            const size_t start = work, width = candidates.size();
            while (candidates.size() >= 12) {
                // Extrapolate only after a full sample, and only when a
                // helper is waiting. Keep small residuals on the owner.
                const size_t spent = work - start;
                if (spent >= (level ? 256u : 512u) &&
                    pool && pool->available.load(std::memory_order_relaxed) &&
                    donate(plan, d, pivot, candidates, spent, width - candidates.size())) {
                    if (total >= cap)
                        return;
                    candidates = {};
                    break;
                }
                for (const uint &v : candidates.first(8)) {
                    visit(v);
                    if (total >= cap)
                        return;
                }
                candidates = candidates.subspan(8);
            }
        }
        for (const uint &v : candidates) {
            visit(v);
            if (total >= cap)
                return;
        }
        for (uint p = first; p != none; p = links[p].next) {
            auto x = links[p];
            if (x.edge == pivot.edge && x.label == step.label)
                try_one(x.to);
            if (total >= cap)
                return;
        }
    }

    size_t browse(Branches &job) {
        size_t taken = 0;
        // Use progressively finer claims as the exposed range drains.
        while (total < cap) {
            const size_t next = job.next.load(std::memory_order_relaxed);
            if (next >= job.candidates.size())
                break;
            const size_t left = job.candidates.size() - next;
            const size_t batch = left > 2 * job.grain * job.fanout ? job.grain : 1;
            const size_t i = job.next.fetch_add(batch, std::memory_order_relaxed);
            if (i >= job.candidates.size())
                break;
            auto part = job.candidates.subspan(i, std::min(batch, job.candidates.size() - i));
            if (job.plan[job.depth].simple)
                scan<true>(job.plan, job.depth, job.pivot, part, none);
            else
                scan(job.plan, job.depth, job.pivot, part, none);
            taken += part.size();
        }
        return taken;
    }

    bool donate(std::span<const Step> plan, size_t d, Required pivot,
                std::span<const uint> candidates, size_t spent, size_t sampled) {
        // Costs are DFS work units per visited sibling. Division keeps
        // the residual-work test bounded even on very wide frontiers.
        const size_t cost = std::max<size_t>(1, spent / sampled);
        if (cost <= (level ? 1023u : 4095u) / candidates.size())
            return false;
        auto &p = *pool;
        std::unique_lock guard(p.lock, std::try_to_lock);
        if (!guard || !p.idle || p.offer)
            return false;
        Branches job{plan, d, level + 1, pivot, candidates, path, tail, head.data, home};
        // Snapshot under the lock. Later changes in idle count affect
        // only load balance, never which candidates belong to this job.
        job.fanout = 1 + p.idle;
        job.grain = std::clamp<size_t>(512 / cost, 1, 8);
        p.offer = &job;
        p.available.store(false, std::memory_order_relaxed);
        ++p.splits;
        guard.unlock();
        p.changed.notify_all();
        // Descendants can publish as soon as the outer range drains.
        // Joining happens bottom-up, before the parent prefix is released.
        ++level;
        browse(job);
        --level;
        guard.lock();
        p.withdraw(job);
        job.joined.wait(guard, [&] { return !job.helpers; });
        if (job.stolen) {
            ++p.shared;
            p.maxLevel = std::max(p.maxLevel, job.level);
            if (level) {
                ++p.nested;
                p.relayed += borrower;
                p.nestedCandidates += job.stolen;
            }
        }
        p.stolen += job.stolen;
        total += std::min(cap - total, job.sum);
        return true;
    }

    // Idle probes can lend their private scratch both before the write
    // gate and after committing rows. A borrower never advances the heads.
    template<class Commit>
    void retire(Domains &domains, int team, Commit commit) {
        auto &p = *pool;
        const int threshold = team - team / 8;
        domains.arrive(team, threshold);
        // Late arrivals can join the writers without first contending
        // with the entire awakened pool for its offer mutex.
        bool wrote = domains.arrived.load() >= threshold;
        if (wrote) {
            commit();
            if (domains.arrived.load() == team)
                return;
        }
        std::unique_lock guard(p.lock);
        for (;;) {
            if (!wrote && domains.arrived.load() >= threshold) {
                guard.unlock();
                commit();
                wrote = true;
                if (domains.arrived.load() == team)
                    return;
                guard.lock();
            }
            if (domains.arrived.load() == team)
                return;
            if (!p.offer) {
                // Keep helpers for late splits without parking a whole
                // socket on the last owner's condition variable.
                if (wrote && !p.shared && p.idle >= 4)
                    return;
                ++p.idle;
                p.available.store(true, std::memory_order_relaxed);
                p.changed.wait(guard, [&] {
                    return p.offer || domains.arrived.load() >= (wrote ? team : threshold);
                });
                --p.idle;
                p.available.store(p.idle && !p.offer, std::memory_order_relaxed);
                continue;
            }
            Branches &job = *p.offer;
            ++job.helpers;
            guard.unlock();
            resetHubs();
            work = 0;
            validSlots = 0;
            path = job.path;
            head.data = job.head;
            tail = job.tail;
            total = 0;
            borrower = true;
            level = job.level;
            const auto taken = browse(job);
            level = 0;
            borrower = false;
            guard.lock();
            job.stolen += taken;
            if (home != job.ownerNode) {
                p.remoteCandidates += taken;
                ++p.remoteBorrows;
            }
            job.sum += std::min(cap - job.sum, total);
            if (!--job.helpers)
                job.joined.notify_one();
            p.withdraw(job);
        }
    }
    // Join the two arms of a residual path at their common vertex.
    // Simple cycles only exclude the anchor. A suffix in a larger query
    // must also avoid all other vertices already bound by the prefix.
    struct Entry {
        uint mid, inner[4];
        int next;
    };
    std::unique_ptr<Entry[]> table;
    size_t used = 0;
    // A bit validates a bucket for this join. Only clear the bitmap.
    // Left-arm overflow falls back to DFS before a 16-bit index can wrap.
    std::array<uint16_t, 8192> heads;
    std::array<uint64_t, 128> occupied;
    uint walk[5]{};
    uint a, b;
    template <int N, bool Left, bool CheckPrefix, int D = 0> void arm(uint v, const uint *labels) {
        constexpr int cut = (N - 1) / 2;
        constexpr int len = Left ? cut : N - 1 - cut;
        constexpr int k = Left ? D : N - 3 - D;
        auto visit = [&](uint w) {
            if constexpr (!Left && D + 1 == len) {
                if (!(occupied[(w / 64) % occupied.size()] & (uint64_t{1} << (w % 64))))
                    return;
            }
            if constexpr (CheckPrefix) {
                if (std::find(path.begin(), path.begin() + prefix, w) != path.begin() + prefix)
                    return;
            }
            if (w == a || w == b || std::find(walk, walk + D, w) != walk + D)
                return;
            if constexpr (D + 1 < len) {
                walk[D] = w;
                arm<N, Left, CheckPrefix, D + 1>(w, labels);
            } else {
                auto &h = heads[w % heads.size()];
                if constexpr (Left) {
                    auto &word = occupied[(w / 64) % occupied.size()];
                    const auto bit = uint64_t{1} << (w % 64);
                    Entry x{w, {}, (word & bit) ? h : -1};
                    word |= bit;
                    std::copy_n(walk, D, x.inner);
                    h = static_cast<uint16_t>(used);
                    table[used++] = x;
                } else {
                    for (int i = h; i >= 0; i = table[i].next) {
                        auto &x = table[i];
                        if (x.mid != w)
                            continue;
                        bool ok = true;
                        for (int j = 0; j < cut - 1; ++j)
                            for (int t = 0; t < D; ++t)
                                ok &= x.inner[j] != walk[t];
                        total += ok;
                        if (total >= cap)
                            return;
                    }
                }
            }
        };
        auto next = rows.neighbors(v, labels[k]);
        for (size_t i = 0; i < next.size(); ++i) {
#if defined(__GNUC__) || defined(__clang__)
            if constexpr (D + 1 < len) {
                if (i + 4 < next.size()) {
                    const auto future = next[i + 4];
                    __builtin_prefetch(rows.offsets + rows.stride * future + labels[Left ? k + 1 : k - 1]);
                    __builtin_prefetch(head.address(future));
                }
            }
#endif
            visit(next[i]);
            if (total >= cap || used >= 65536) [[unlikely]]
                return;
        }
        for (uint p = head[v]; p != none; p = links[p].next) {
            auto w = links[p].to;
            if (links[p].label != labels[k])
                continue;
            visit(w);
            if (total >= cap || used >= 65536) [[unlikely]]
                return;
        }
    }
    template <int N, bool CheckPrefix> bool meet(const uint *labels) {
        used = 0;
        occupied.fill(0);
        arm<N, true, CheckPrefix>(a, labels);
        if (used >= 65536)
            return false;
        if (used)
            arm<N, false, CheckPrefix>(b, labels);
        return true;
    }
    // A failed join has only built the left table. DFS can retry
    // the original prefix without rolling back any match counts.
    template <bool CheckPrefix>
    bool joinPath(size_t n, const Directions &route, uint left, uint right, size_t depth) {
        a = left;
        b = right;
        prefix = depth;
        const uint *labels = route.fwd.data();
        auto x = rows.neighbors(a, labels[0]).size();
        auto y = rows.neighbors(b, labels[n - 1]).size();
        auto empty = [&](uint u, uint label) {
            for (uint p = head[u]; p != none; p = links[p].next)
                if (links[p].label == label)
                    return false;
            return true;
        };
        if ((!x && empty(a, labels[0])) || (!y && empty(b, labels[n - 1])))
            return true;
        if (n >= 4) {
            // Estimate two-hop fanout, counting a nonempty delta list
            // as one possible continuation. Only a zero proves emptiness.
            auto paths = [&](uint root, const uint *sequence) {
                size_t count = 0;
                auto add = [&](uint w) {
                    if (w != a && w != b)
                        count += rows.neighbors(w, sequence[1]).size() + (head[w] != none);
                };
                for (uint w : rows.neighbors(root, sequence[0]))
                    add(w);
                for (uint p = head[root]; p != none; p = links[p].next)
                    if (links[p].label == sequence[0])
                        add(links[p].to);
                return count;
            };
            x = paths(a, route.fwd.data());
            y = paths(b, route.rev.data());
            if (!x || !y)
                return true;
        }
        // Put higher fanout on the shorter arm, or build the smaller
        // table when both arms have the same length.
        if ((n % 2 == 0 && x < y) || (n % 2 != 0 && x > y)) {
            std::swap(a, b);
            labels = route.rev.data();
        }
        if (!table)
            table.reset(new Entry[65536]);
        switch (n) {
        case 3: return meet<5, CheckPrefix>(labels);
        case 4: return meet<6, CheckPrefix>(labels);
        case 5: return meet<7, CheckPrefix>(labels);
        case 6: return meet<8, CheckPrefix>(labels);
        case 7: return meet<9, CheckPrefix>(labels);
        case 8: return meet<10, CheckPrefix>(labels);
        default: return false;
        }
    }
    struct Start { unsigned index; bool reverse; };
    using Dispatch = std::array<std::vector<Start>, 256>;
    const Dispatch *dispatch = nullptr;
    const Plan *alternative = nullptr;
    Trial *trials = nullptr;
    // The low/high halves mark at least one/two neighbours per label.
    // Check the immutable rows first, then only links visible to this
    // worker. Passing is necessary, but DFS still checks every constraint.
    bool fits(uint v, uint32_t need) const {
        uint32_t have = rows.masks[v];
        if (rows.runs)
            return (have & need) == need;
        if ((have & need) == need)
            return true;
        for (uint p = head[v]; p != none; p = links[p].next) {
            uint32_t bit = 1u << links[p].label;
            have |= bit | ((have & bit) << 16);
        }
        return (have & need) == need;
    }
    size_t groupedSearch(const InsertUnit &edge) {
        total = 0;
        auto key = rows.labels[edge.id1] * 16 + rows.labels[edge.id2];
        for (auto [index, reverse] : (*dispatch)[key]) {
            if (total >= cap)
                break;
            path[0] = reverse ? edge.id2 : edge.id1;
            path[1] = reverse ? edge.id1 : edge.id2;
            if (rows.masks && (!fits(path[0], plans[index][0].need) ||
                               !fits(path[1], plans[index][1].need)))
                continue;
            if (support && (!(support[path[0]] & plans[index][0].role) ||
                            !(support[path[1]] & plans[index][1].role)))
                continue;
            tail = tails ? tails + index : nullptr;
            validSlots = 0;
            if (!alternative || alternative[index].empty()) {
                extend(plans[index], 2);
                continue;
            }
            auto &trial = trials[index];
            if (support) {
                const auto started = work;
                trial.paired(total, cap, [&](bool other, bool warmup) {
                    // A depth has a different meaning under each order.
                    // Invalidate the per-plan memo table on every
                    // entry, including a retry after a partial traversal.
                    work = started;
                    validSlots = 0;
                    // The alternative may visit an enormous intermediate
                    // product. Limit speculative exploration during training.
                    if (warmup && other)
                        allowance = started + 65536;
                    extend(other ? alternative[index] : plans[index], 2);
                    const bool complete = work <= allowance;
                    allowance = SIZE_MAX;
                    return complete;
                });
                continue;
            }
            int choice = trial.choice.load(std::memory_order_relaxed);
            if (choice >= 0) {
                extend(choice ? alternative[index] : plans[index], 2);
                continue;
            }
            const auto k = trial.issued.fetch_add(1, std::memory_order_relaxed);
            if (k >= Trial::samples) {
                extend(plans[index], 2);
                continue;
            }
            const auto begin = Clock::now();
            extend(k % 2 ? alternative[index] : plans[index], 2);
            const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - begin).count();
            trial.sum[k % 2].fetch_add(std::sqrt(std::max<int64_t>(ns, 0)), std::memory_order_relaxed);
            if (trial.done.fetch_add(1, std::memory_order_acq_rel) + 1 == Trial::samples)
                trial.choice.store(trial.sum[1].load() * 21 < trial.sum[0].load() * 20, std::memory_order_relaxed);
        }
        return total;
    }
    // With a single vertex label, degree skew is mostly determined
    // by edge type. Choose the narrowest visible typed list at each
    // prefix rather than expanding a hub in a fixed plan order.
    uint degree(uint v, uint slot) const {
        auto n = rows.neighbors(v, slot).size();
        if (!(rows.runs->changing & (1u << slot)))
            return n;
        const auto edge = rows.runs->edge[slot];
        for (uint p = head[v]; p != none; p = runs[p].next)
            if (links[p].edge == edge)
                n += runs[p].count;
        return n;
    }
    bool adjacent(uint u, uint v, uint slot) const {
        if (degree(u, slot) > degree(v, slot))
            std::swap(u, v);
        return across(u, v, slot);
    }
    // Only the current prefix contributes edges. If this type is absent
    // from the insertion stream, the static interval is the whole row.
    bool across(uint u, uint v, uint slot) const {
        auto list = rows.neighbors(u, slot);
        if (list.size() <= 12 ? std::find(list.begin(), list.end(), v) != list.end()
                              : std::binary_search(list.begin(), list.end(), v))
            return true;
        if (rows.runs->changing & (1u << slot)) {
            const auto edge = rows.runs->edge[slot];
            for (uint p = head[u]; p != none;) {
                if (links[p].edge != edge)
                    p = runs[p].next;
                else if (links[p].to == v)
                    return true;
                else
                    p = links[p].next;
            }
        }
        return false;
    }

    // Step masks are in query vertex space, as is path[] on both
    // kernels. The chosen static order always extends a connected prefix.
    bool ordered(const EdgeRuns::BoundStep *step, uint &budget) {
        const auto &types = *rows.runs;
        const uint role = step->role;
        const auto &r = types.roles[role];
        if (!step->parents)
            return false;
        auto parent = std::countr_zero(step->parents);
        const auto otherParents = step->parents & (step->parents - 1);
        auto width = degree(path[parent], r.slot[parent]);
        for (uint mask = otherParents; mask; mask &= mask - 1) {
            const auto i = std::countr_zero(mask);
            const auto n = degree(path[i], r.slot[i]);
            if (n < width) {
                parent = i;
                width = n;
            }
        }
        if (!width)
            return true;
        const uint u = path[parent], slot = r.slot[parent];
        const uint other = step->parents & ~(1u << parent);
        const uint distinct = step->exclude & ~(1u << parent);
        if (step->last && !other) {
            for (uint bits = distinct; bits; bits &= bits - 1)
                width -= adjacent(u, path[std::countr_zero(bits)], slot);
            total += std::min<size_t>(cap - total, width);
            return true;
        }
        // Bound enumerated candidates. The degree-only leaf costs
        // no enumeration and is deliberately outside this budget.
        if (width > budget)
            return false;
        budget -= width;
        auto visit = [&](uint v) {
            if (!(rows.masks[v] & (1u << role)))
                return true;
            for (uint bits = distinct; bits; bits &= bits - 1)
                if (path[std::countr_zero(bits)] == v)
                    return true;
            for (uint bits = other; bits; bits &= bits - 1) {
                auto i = std::countr_zero(bits);
                if (!adjacent(path[i], v, r.slot[i]))
                    return true;
            }
            if (step->last) {
                ++total;
                return true;
            }
            path[role] = v;
            return ordered(step + 1, budget);
        };
        for (uint v : rows.neighbors(u, slot)) {
            if (!visit(v))
                return false;
            if (total >= cap)
                return true;
        }
        if (types.changing & (1u << slot)) {
            for (uint p = head[u]; p != none;) {
                if (links[p].edge != types.edge[slot]) {
                    p = runs[p].next;
                    continue;
                }
                if (!visit(links[p].to))
                    return false;
                if (total >= cap)
                    return true;
                p = links[p].next;
            }
        }
        return true;
    }

    void typedDfs(uint32_t bound, uint32_t pending) {
        const auto &types = *rows.runs;
        // Residual components can multiply when neither an edge nor
        // a possible injectivity conflict connects their domains.
        if (std::popcount(pending) > 2) {
            uint part = 0, todo = pending & (0u - pending);
            while (todo) {
                const uint i = std::countr_zero(todo);
                part |= 1u << i;
                todo |= (types.roles[i].adjacent | types.conflict[i]) & pending;
                todo &= ~part;
            }
            if (part != pending) {
                const auto before = total;
                typedDfs(bound, part);
                const auto factor = total - before;
                if (!factor)
                    return;
                total = before;
                typedDfs(bound, pending ^ part);
                const auto added = total - before;
                total = added > (cap - before) / factor ? cap : before + added * factor;
                return;
            }
        }
        uint best = none, pivot = 0, role = 0, slot = 0;
        for (uint mask = bound; mask; mask &= mask - 1) {
            uint i = std::countr_zero(mask);
            const auto &a = types.roles[i];
            for (uint todo = a.adjacent & pending; todo; todo &= todo - 1) {
                const uint j = std::countr_zero(todo);
                const auto n = degree(path[i], a.slot[j]);
                if (!n)
                    return;
                // Identical pendant siblings use a falling factorial.
                // Only factor if no other pending role can take a
                // sibling candidate, even in the full graph.
                const uint siblings = types.siblings[j] & pending;
                if (siblings && !(types.conflict[j] & (pending ^ siblings))) {
                    size_t available = n;
                    for (uint m = bound & types.conflict[j] & ~(1u << i); m; m &= m - 1)
                        available -= adjacent(path[i], path[std::countr_zero(m)], a.slot[j]);
                    if (available < unsigned(std::popcount(siblings)))
                        return;
                    size_t factor = 1;
                    for (uint m = siblings; m && factor < cap; m &= m - 1) {
                        factor = factor > cap / available ? cap : factor * available;
                        --available;
                    }
                    if (pending == siblings) {
                        total += std::min(cap - total, factor);
                        return;
                    }
                    const auto before = total;
                    typedDfs(bound, pending ^ siblings);
                    const auto added = total - before;
                    total = added > (cap - before) / factor ? cap : before + added * factor;
                    return;
                }
                // Delay non-factorable leaves until the connected core
                // is bound. They cannot expose another internal vertex.
                if (siblings && (types.internal & pending))
                    continue;
                if (n < best) {
                    best = n;
                    pivot = i;
                    role = j;
                    slot = a.slot[j];
                }
            }
        }
        const uint u = path[pivot];
        const auto &r = types.roles[role];
        const auto other = r.adjacent & bound & ~(1u << pivot);
        const auto remaining = pending ^ (1u << role);
        if (!remaining && !other) {
            for (uint mask = bound & types.conflict[role] & ~(1u << pivot); mask; mask &= mask - 1)
                best -= adjacent(u, path[std::countr_zero(mask)], slot);
            total += std::min<size_t>(cap - total, best);
            return;
        }
        auto visit = [&](uint v) {
            if (!(rows.masks[v] & (1u << role)))
                return;
            for (uint mask = bound & types.conflict[role]; mask; mask &= mask - 1)
                if (path[std::countr_zero(mask)] == v)
                    return;
            for (uint mask = other; mask; mask &= mask - 1) {
                const auto j = std::countr_zero(mask);
                if (!adjacent(path[j], v, r.slot[j]))
                    return;
            }
            if (!remaining)
                ++total;
            else {
                path[role] = v;
                typedDfs(bound | (1u << role), remaining);
            }
        };
        for (uint v : rows.neighbors(u, slot)) {
            visit(v);
            if (total >= cap)
                return;
        }
        if (!(types.changing & (1u << slot)))
            return;
        for (uint p = head[u]; p != none;) {
            if (links[p].edge == types.edge[slot]) {
                visit(links[p].to);
                if (total >= cap)
                    return;
                p = links[p].next;
            } else
                p = runs[p].next;
        }
    }
    size_t typedSearch(const InsertUnit &e) {
        total = 0;
        const auto &types = *rows.runs;
        for (size_t i = 0; i < types.anchors.size(); ++i) {
            auto [a, b] = types.anchors[i];
            if (types.edge[types.roles[a].slot[b]] != e.label)
                continue;
            for (int flip = 0; flip < 2 && total < cap; ++flip) {
                path[a] = flip ? e.id2 : e.id1;
                path[b] = flip ? e.id1 : e.id2;
                const auto bound = (1u << a) | (1u << b);
                if (!(rows.masks[path[a]] & (1u << a)) || !(rows.masks[path[b]] & (1u << b)))
                    continue;
                trials[i].paired(total, cap, [&](bool fixed, bool) {
                    if (fixed) {
                        uint budget = 8192;
                        return ordered(types.compiled[i].data(), budget);
                    }
                    typedDfs(bound, types.all ^ bound);
                    return true;
                });
            }
        }
        return total;
    }
    size_t search(const InsertUnit &edge) {
        if (runs)
            return typedSearch(edge);
        total = 0;
        // Fix the anchor in the mapping, without inserting it. In an
        // injective match no other query edge can use that same pair.
        for (size_t i = 0; i < plans.size(); ++i) {
            const auto &plan = plans[i];
            if (plan[1].back.front().edge != edge.label)
                continue;
            for (int flip = 0; flip < 2 && total < cap; ++flip) {
                path[0] = flip ? edge.id2 : edge.id1;
                path[1] = flip ? edge.id1 : edge.id2;
                if (rows.labels[path[0]] != plan[0].label ||
                    rows.labels[path[1]] != plan[1].label)
                    continue;
                if (rows.runs && (!fits(path[0], plan[0].need) || !fits(path[1], plan[1].need)))
                    continue;
                if (routes.empty() || !joinPath<false>(plan.size() - 2, routes[i], path[0], path[1], 0))
                    extend(plan, 2);
            }
        }
        return total;
    }
};

struct ResetLayer {
    std::function<void(uint, const std::vector<uint>&, size_t&)>& layer;
    ~ResetLayer() { layer = {}; }
};
} // namespace

void InterExecutor::SafeUpdates(size_t& edges, size_t& changed, size_t& positive, size_t& negative,
                                std::atomic_bool& stop, size_t threads, const std::string& mode) {
    auto* gf = dynamic_cast<Parallel_Graphflow*>(matching_instance_);
    const auto& stream = data_graph_.updates_vec_;
    if (!gf || !threads || gf->homomorphism_ || gf->print_enumeration_results_ ||
        gf->query_.NumVertices() < 3 || gf->query_.NumVertices() > 32)
        throw std::invalid_argument("safe modes require parallel_graphflow, fixed vertices, edge insertions, 3-32 query vertices and positive thread count");
    // Validate the stream once, including the edge-label summary used
    // by Rows. Never dereference an invalid endpoint, even on a bad stream.
    bool invalid = false, missing = false, loops = false, labelled = false;
    uint64_t inputTypes = 0;
    const auto nv = data_graph_.NumVertices();
    const auto &vertex_labels = data_graph_.vlabels_;
#pragma omp parallel for if(mode == "safe_parallel" && stream.size() >= 8192) num_threads(threads) schedule(static) reduction(|| : invalid, missing, loops, labelled) reduction(| : inputTypes)
    for (size_t i = 0; i < stream.size(); ++i) {
        const auto &e = stream[i];
        if (e.type != 'e' || !e.is_add) {
            invalid = true;
            continue;
        }
        if (e.id1 >= nv || e.id2 >= nv || vertex_labels[e.id1] == NOT_EXIST || vertex_labels[e.id2] == NOT_EXIST)
            missing = true;
        loops |= e.id1 == e.id2;
        labelled |= e.label != 0;
        inputTypes |= uint64_t{1} << (e.label & 63);
    }
    if (invalid)
        throw std::invalid_argument("safe modes require edge insertions");
    if (missing)
        throw std::invalid_argument("missing endpoint in insertion stream");
    if (mode == "safe_parallel") {
        if (loops)
            throw std::invalid_argument("safe_parallel requires a loop-free insertion stream");
        auto t0 = Clock::now();
        // This hash may collide. Only disjoint sets establish that
        // every update is safe, including labels introduced by the stream.
        uint64_t queryTypes = 0;
        for (uint v = 0; v < gf->query_.NumVertices(); ++v)
            for (uint l : gf->query_.GetNeighborLabels(v))
                queryTypes |= uint64_t{1} << (l & 63);
        if (!(inputTypes & queryTypes) && !std::getenv("PCSM_SAFE_VERIFY") && !stream.empty()) {
            if (const char *path = std::getenv("PCSM_SAFE_TRACE"); path && !std::ofstream(path))
                throw std::runtime_error("cannot open PCSM_SAFE_TRACE");
            edges = stream.size();
            std::cout << "Parallel applied=0 active=0 min_jobs=0 max_jobs=0 jobs=0 head_loads=0"
                      << " partitions=0 advances=0 splits=0 shared=0 stolen=0 nested=0 nested_candidates=0"
                      << " relayed=0 max_level=0 remote_candidates=0 remote_borrows=0 domains=0"
                      << " replica_bytes=0 remote_loads=0 writers=0 search=0 write=0 span_ms=0 begin_ms=0 end_ms=0"
                      << " algorithm=empty init=0 pipeline=0 tail=0\n";
            return;
        }
        Projection projection(data_graph_, gf->query_, labelled, threads);
        const auto &query = projection.width ? projection.pattern : gf->query_;
        EdgeRuns types(data_graph_, query, labelled);
        Rows rows(data_graph_, query, false, threads, labelled, projection.width ? &projection : nullptr,
                  types.maxWidth ? &types : nullptr);
        // Keep the leaf factorization's original core order. A pendant
        // path can look small to the component heuristic even when it
        // opens a large product before the cyclic constraints are bound.
        bool closeCycles = query.NumEdges() > query.NumVertices() && rows.grouped() && !rows.edge_labels;
        for (uint v = 0; closeCycles && v < query.NumVertices(); ++v)
            closeCycles = query.GetDegree(v) >= 2;
        auto orders = gf->order_vs_;
        if (closeCycles)
            for (auto &order : orders)
                closeComponents(query, order);
        auto plans = makePlans(query, orders);
        // All single-edge-label classifications depend only on the two
        // vertex labels. Use Classify itself to fill this small truth table.
        std::array<uint, 16> representative{};
        uint8_t safe_pair[16][16]{};
        const bool memoize = rows.grouped() && !rows.edge_labels;
        if (memoize) {
            for (size_t i = 0; i < plans.size(); ++i)
                orderLeaves(plans[i], query, orders[i]);
            size_t missing = rows.stride - 1;
            representative.fill(NOT_EXIST);
            for (uint v = 0; v < rows.vertices && missing; ++v) {
                const auto label = rows.labels[v];
                if (label < 16 && vertex_labels[v] != NOT_EXIST && representative[label] == NOT_EXIST) {
                    representative[label] = v;
                    --missing;
                }
            }
            for (size_t a = 0; a + 1 < rows.stride; ++a)
                for (size_t b = 0; b + 1 < rows.stride; ++b)
                    if (representative[a] != NOT_EXIST && representative[b] != NOT_EXIST)
                        safe_pair[a][b] = gf->Classify(representative[a], representative[b], 0);
        }
        const auto routes = cyclePaths(query, rows, gf->order_vs_);

        std::vector<Tail> tails;
        if (closeCycles)
            for (const auto &order : orders)
                tails.push_back(findTail(query, order, rows.stride - 1));
        Probe::Dispatch dispatch;
        // Only unlabelled edges use this index. Include both orientations,
        // even if the endpoint labels coincide. The anchor itself has not
        // been published, so it is excluded from the required labels.
        const bool indexed = memoize && routes.empty();
        if (indexed)
            for (uint i = 0; i < plans.size(); ++i) {
                prepareSuffixes(plans[i], !rows.masks, rows.vertices <= (1u << 21));
                for (size_t j = 2; j < plans[i].size(); ++j) {
                    if (plans[i][j].label >= 16)
                        continue;
                    for (auto req : plans[i][j].back) {
                        if (plans[i][req.parent].label < 16) {
                            auto &need = plans[i][j].need;
                            const auto bit = 1u << plans[i][req.parent].label;
                            need |= bit | ((need & bit) << 16);
                        }
                        auto &mask = plans[i][req.parent].need;
                        uint32_t bit = 1u << plans[i][j].label;
                        mask |= bit | ((mask & bit) << 16);
                    }
                }
                auto a = plans[i][0].label, b = plans[i][1].label;
                if (a < 16 && b < 16) {
                    dispatch[16 * a + b].push_back({i, false});
                    dispatch[16 * b + a].push_back({i, true});
                }
            }
        std::vector<Plan> alternatives;
        std::unique_ptr<Trial[]> trials;
        if (indexed && !rows.masks && query.NumVertices() >= 6 && query.NumVertices() <= 12) {
            auto other = orders;
            for (auto &order : other)
                orderByWidth(query, order, rows.vertices <= (1u << 21) ? 3 : 2);
            if (other != orders) {
                alternatives = makePlans(query, other);
                trials.reset(new Trial[orders.size()]);
                for (size_t i = 0; i < other.size(); ++i) {
                    if (other[i] == orders[i]) {
                        alternatives[i].clear();
                        continue;
                    }
                    orderLeaves(alternatives[i], query, other[i]);
                    prepareSuffixes(alternatives[i], true, rows.vertices <= (1u << 21));
                }
            }
        }
        // Necessary per-vertex requirements. Include the anchor because
        // typed masks summarize the base plus the entire insertion stream.
        if (rows.runs && types.vl != 1)
            for (auto &plan : plans)
                for (auto &step : plan)
                    for (auto b : step.back) {
                        auto mark = [&](Step &x, const Step &y) {
                            const auto bit = 1u << (types.code(x.label, y.label, b.edge) - 1);
                            x.need |= bit | ((x.need & bit) << 16);
                        };
                        mark(step, plan[b.parent]);
                        mark(plan[b.parent], step);
                    }
        std::vector<uint> selected;
        selected.reserve(stream.size());
        // Keep filtered positions in disjoint stream slices. Concatenating
        // them by slice preserves order even when tasks finish out of order.
        constexpr size_t batch = 2048;
        const size_t slices = (stream.size() + batch - 1) / batch;
        std::vector<size_t> sizes(slices);
        std::unique_ptr<uint[]> candidates(new uint[stream.size()]);
#pragma omp parallel for schedule(static) num_threads(threads)
        for (size_t k = 0; k < slices; ++k) {
            size_t n = 0;
            for (size_t i = k * batch; i < std::min(stream.size(), (k + 1) * batch); ++i) {
#if defined(__GNUC__) || defined(__clang__)
                if (memoize && !projection.width && i + 24 < stream.size())
                    __builtin_prefetch(data_graph_.neighbors_[stream[i + 24].id1].data());
#endif
                const auto &e = stream[i];
                const bool safe =
                    memoize ? safe_pair[rows.labels[e.id1]][rows.labels[e.id2]]
                            : rows.runs ? !types.code(vertex_labels[e.id1], vertex_labels[e.id2], e.label)
                                        : gf->Classify(e.id1, e.id2, e.label);
                if (!safe) {
                    const auto &ns = data_graph_.neighbors_[e.id1];
                    if (!std::binary_search(ns.begin(), ns.end(), e.id2))
                        candidates[k * batch + n++] = i;
                }
            }
            sizes[k] = n;
        }
        for (size_t k = 0; k < slices; ++k) {
            auto p = candidates.get() + k * batch;
            selected.insert(selected.end(), p, p + sizes[k]);
        }
        // For compact head tables, trade some extra replay for fewer
        // seeds. Workers start from both ends to limit replay distance.
        // Prefix repair and band alignment both use this same unit.
        const bool compact = indexed && !projection.width && rows.vertices <= (1u << 21);
        const bool bidirectional = threads >= 24 && compact;
        const size_t grain = threads >= 24 ? 8 : 16;

        Delta delta(rows.vertices, selected.size());
        Support support;
        // Amortize a four-byte domain per vertex on long enough streams.
        // Keep the extra array within 8 MiB and reuse existing row passes.
        if (compact && !rows.masks && query.NumVertices() >= 8 && selected.size() >= 8192)
            support.prepare(query, rows.vertices);
        rows.summary = support.roles.get();
        LeafIndex index;
        if (indexed && !rows.masks && selected.size() >= 16384)
            index.prepare(plans, rows);
        if (rows.runs && types.vl == 1) {
            delta.runs.reset(new Delta::Run[2 * selected.size()]);
            for (const auto &order : orders)
                types.anchors.emplace_back(order[0], order[1]);
        }
        delta.build(stream, rows.labels, threads, selected, rows, data_graph_.neighbors_, index);
        // Bound shared storage to at most eight head arrays. Give each partition
        // several workers and keep the start aligned to the queue grain.
        const size_t parts = bidirectional ? 2 : std::clamp<size_t>(threads / 4, 1, 8);
        const size_t band =
            std::max<size_t>(8192, ((selected.size() + parts * grain - 1) / (parts * grain)) * grain);
        // A few small snapshots do not amortize a parallel first-touch
        // pass. Share the same storage layout, but leave those on normal pages.
        delta.sparse = selected.size() < rows.vertices / 16;
        const size_t headCount = delta.sparse ? 2 * selected.size() + 1 : rows.vertices;
        const bool preTouch = !delta.sparse && selected.size() > 4 * band &&
                              headCount >= (1u << 20) / 4;
        if (selected.size() > band) {
            const size_t n = (selected.size() - 1) / band;
            if (headCount > std::numeric_limits<size_t>::max() / sizeof(uint) / n)
                throw std::length_error("partition heads");
            delta.snapshots.reset(new uint[n * headCount]);
            if (preTouch)
                largePages(delta.snapshots.get(), n * headCount);
            for (size_t k = 0; k < n; ++k)
                delta.seeds.push_back(delta.snapshots.get() + k * headCount);
            if (delta.sparse)
                std::fill_n(delta.snapshots.get(), n * headCount, Delta::none);
        }
        std::unique_ptr<size_t[]> counts(new size_t[selected.size()]);
        // One allocation, disjoint first-touch slices. No worker needs to
        // initialize its slice until it acquires its first nonempty partition.
        // Avoid splitting a huge page between first-touch owners. Keep the
        // original cache-line layout for small per-worker arrays.
        constexpr size_t huge = (2u << 20) / sizeof(uint);
        const size_t alignment = headCount >= huge / 2 ? huge : 16;
        const size_t pitch = (headCount + alignment - 1) / alignment * alignment;
        const size_t limit = std::numeric_limits<size_t>::max() / sizeof(uint);
        if (pitch && threads > (limit - alignment) / pitch)
            throw std::length_error("worker heads");
        const size_t capacity = pitch * threads + alignment;
        std::unique_ptr<uint[]> arena(new uint[capacity]);
        void *base = arena.get();
        size_t bytes = capacity * sizeof(uint);
        auto *heads = static_cast<uint *>(std::align(alignment * sizeof(uint), pitch * threads * sizeof(uint),
                                                    base, bytes));
        largePages(heads, pitch * threads);
        auto reserveBlock = [&](size_t k) {
            const size_t end = std::min(rows.vertices, (k + 1) * Rows::span);
            for (size_t v = k * Rows::span; v < end; ++v) {
#if defined(__GNUC__) || defined(__clang__)
                if (v + 32 < end && delta.scratch[v + 32] != Delta::none) {
                    __builtin_prefetch(&delta.links[delta.scratch[v + 32]]);
                    __builtin_prefetch(data_graph_.neighbors_[v + 32].data());
                    __builtin_prefetch(data_graph_.elabels_[v + 32].data());
                }
#endif
                if (support.roles)
                    support.finish(v, rows, delta);
                size_t extra = 0;
                for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                    if (rows.runs) {
                        const auto &link = delta.links[p];
                        const auto bit = 1u << (types.code(vertex_labels[v], link.label, link.edge) - 1);
                        auto &mask = rows.masks[v];
                        mask |= bit | ((mask & bit) << 16);
                    }
                    ++extra;
                }
                if (!extra)
                    continue;
                if (delta.runs)
                    delta.indexRuns(delta.scratch[v]);
                data_graph_.ReserveNeighbors(v, extra);
            }
        };
        Domains domains(delta.nodes);
        const bool replicate = index.copies.size() > 1;
        // On wide teams, overlap adjacency reservations with seed construction.
        // The other workers only touch immutable links and shared seed tables.
#pragma omp parallel num_threads(threads)
        {
            const size_t tid = omp_get_thread_num();
            const size_t team = omp_get_num_threads();
            const size_t writers = delta.seeds.empty() || team < 24 ? team : team / 2;
            // Fault in each large page once before different workers
            // populate the rows that fall within the same page.
            if (preTouch) {
#pragma omp for schedule(static, 1)
                for (size_t j = 0; j < headCount * delta.seeds.size(); j += huge)
                    delta.snapshots[j] = 0;
            }
            if (replicate && team == delta.nodes.size())
                index.populate(rows, domains, delta.nodes, tid);
            else if (!tid && replicate)
                index.copies.clear(); // never publish a partial replica
            if (tid < writers) {
                for (size_t k = tid; k < rows.blocks.size(); k += writers) {
                    if (team == writers)
                        for (size_t v = k * Rows::span; v < std::min(rows.vertices, (k + 1) * Rows::span); ++v)
                            delta.seedRow(v, band);
                    reserveBlock(k);
                }
            } else {
                const size_t n = team - writers;
                for (size_t v = rows.vertices * (tid - writers) / n;
                     v < rows.vertices * (tid - writers + 1) / n; ++v)
                    delta.seedRow(v, band);
            }
        }
        rows.summary = nullptr;
        if (delta.runs) {
            refine(rows, delta, types, threads);
            types.compile(orders, inputTypes);
            trials.reset(new Trial[orders.size()]);
        }
        std::ofstream trace;
        if (const char *name = std::getenv("PCSM_SAFE_TRACE")) {
            trace.open(name);
            if (!trace)
                throw std::runtime_error("cannot open PCSM_SAFE_TRACE");
        }
        std::vector<size_t> jobs(threads);
        auto ms = [](auto t) {
            return std::chrono::duration<double, std::milli>(Clock::now() - t).count();
        };
        double init_ms = ms(t0);
        t0 = Clock::now();
        struct alignas(64) Timing {
            double search = 0, start = 0, finish = 0;
        };
        std::vector<Timing> timing(threads);
        // Each block exclusively owns both vectors of every row it touches.
        // No scalar graph metadata is published until the team joins.
        alignas(64) std::atomic<size_t> nextBlock{0};
        std::vector<size_t> remoteJobs(threads);
        auto commitRows = [&](size_t tid) {
            bool wrote = false;
            std::vector<std::pair<uint, uint>> pending;
            const double start = ms(t0);
            for (;;) {
                const size_t k = nextBlock.fetch_add(1, std::memory_order_relaxed);
                if (k >= rows.blocks.size())
                    break;
                const size_t end = std::min(rows.vertices, (k + 1) * Rows::span);
                for (size_t v = k * Rows::span; v < end; ++v) {
#if defined(__GNUC__) || defined(__clang__)
                    if (v + 32 < end && delta.scratch[v + 32] != Delta::none) {
                        __builtin_prefetch(&delta.links[delta.scratch[v + 32]]);
                        __builtin_prefetch(data_graph_.neighbors_[v + 32].data(), 1);
                        __builtin_prefetch(data_graph_.elabels_[v + 32].data(), 1);
                    }
#endif
                    uint p = delta.scratch[v];
                    if (p == Delta::none)
                        continue;
                    wrote = true;
                    auto &ns = data_graph_.neighbors_[v];
                    auto &ls = data_graph_.elabels_[v];
                    // Shift a small sorted row directly. With a single zero
                    // edge label the parallel label row only needs an append.
                    if (!rows.edge_labels) {
                        while (p != Delta::none && ns.size() < 32) {
                            const auto &x = delta.links[p];
                            p = x.next;
                            size_t n = ns.size();
                            ns.push_back(x.to);
                            while (n && ns[n - 1] > x.to) {
                                ns[n] = ns[n - 1];
                                --n;
                            }
                            ns[n] = x.to;
                            ls.push_back(0);
                        }
                        if (p == Delta::none)
                            continue;
                    }
                    // Unique neighbours make the final sorted row independent
                    // of insertion order. Use direct inserts for short lists.
                    for (unsigned n = 0; n < 8 && p != Delta::none; ++n) {
                        const auto &x = delta.links[p];
                        p = x.next;
                        auto it = std::lower_bound(ns.begin(), ns.end(), x.to);
                        const auto pos = it - ns.begin();
                        ns.insert(it, x.to);
                        if (rows.edge_labels)
                            ls.insert(ls.begin() + pos, x.edge);
                        else
                            ls.push_back(0);
                    }
                    if (p == Delta::none)
                        continue;
                    // Merge the remainder backwards into reserved capacity so
                    // a high fan-in row does not shift its full tail per edge.
                    pending.clear();
                    for (; p != Delta::none; p = delta.links[p].next)
                        pending.emplace_back(delta.links[p].to, delta.links[p].edge);
                    std::sort(pending.begin(), pending.end());
                    size_t old = ns.size(), out = old + pending.size();
                    ns.resize(out);
                    ls.resize(out);
                    while (!pending.empty()) {
                        --out;
                        if (old && ns[old - 1] > pending.back().first) {
                            --old;
                            ns[out] = ns[old];
                            ls[out] = ls[old];
                        } else {
                            ns[out] = pending.back().first;
                            ls[out] = pending.back().second;
                            pending.pop_back();
                        }
                    }
                }
            }
            if (wrote) {
                timing[tid].start = start;
                timing[tid].finish = ms(t0);
            }
        };
        std::vector<size_t> advances(threads), loads(threads);
        const size_t bands = delta.seeds.size() + 1;
        struct alignas(64) Queue {
            // A single ticket orders claims from both ends. Each half counts
            // chunks, bounded by the paired 32-bit link offsets / grain
            // plus one unsuccessful claim per worker.
            std::atomic<uint64_t> pos{0};
            static size_t taken(uint64_t ticket) {
                return uint32_t(ticket) + size_t(ticket >> 32);
            }
        };
        std::vector<Queue> queues(bands);
        size_t applied = 0;
        const size_t chunks = (selected.size() + grain - 1) / grain;
        std::vector<std::atomic<uint8_t>> claimed(chunks);
        auto unclaimed = [](const auto &flag) { return flag.load(std::memory_order_relaxed) == 0; };
#pragma omp parallel num_threads(threads)
        {
            const int tid = omp_get_thread_num();
            const size_t home = domains.index(currentNode());
            Probe worker{rows, plans, gf->max_num_results_, routes, delta, heads + tid * pitch};
            worker.home = home;
            if (!index.copies.empty())
                worker.projected = index.copies[home].get();
            worker.pool = &domains.pools[localStealing ? home : 0];
            worker.dispatch = &dispatch;
            worker.support = support.roles.get();
            worker.alternative = alternatives.empty() ? nullptr : alternatives.data();
            worker.trials = trials.get();
            worker.tails = tails.empty() ? nullptr : tails.data();
            size_t cursor = 0, done = 0;
            // Neighbouring workers share a queue and its incoming heads.
            const int team = omp_get_num_threads();
            const size_t groups = domains.ids.size();
            // Alternate the direction of full stripes so early and
            // late partitions are spread over the same set of nodes.
            auto owner = [groups, bands](size_t i) {
                const size_t slot = i / groups;
                if ((slot & 1) && slot < bands / groups)
                    return groups - 1 - i % groups;
                return i % groups;
            };
            size_t lane = size_t(tid) * bands / team;
            // Stripe early and late partitions across nodes. Distribute the
            // workers on each node evenly among its initial queues.
            if (localStealing && groups > 1 && home < bands && delta.nodes.size() == size_t(team)) {
                size_t rank = 0, peers = 0;
                for (int t = 0; t < team; ++t)
                    if (delta.nodes[t] == domains.ids[home]) {
                        rank += t < tid;
                        ++peers;
                    }
                if (peers && rank < peers) {
                    const size_t stripe = rank * (1 + (bands - home - 1) / groups) / peers;
                    lane = stripe * groups + owner(stripe * groups + home);
                }
            }
            size_t remote = 0;
            size_t current = bands;
            size_t moves = 0;
            // Adjacent worker IDs take opposite ends on compact wide teams.
            // Both directions share one ticket and stay monotone per lane.
            bool reverse = bidirectional && (tid & 1);
            while (!stop) {
                const auto ticket = queues[lane].pos.fetch_add(reverse ? (uint64_t{1} << 32) : 1,
                                                                std::memory_order_relaxed);
                const size_t begin = lane * (band / grain);
                const size_t limit = std::min(chunks, begin + band / grain);
                if (Queue::taken(ticket) >= limit - begin) {
                    size_t r = 0;
                    // Prefer nearby work, but avoid copying a full seed
                    // for a nearly drained queue when another has a long tail.
                    for (size_t i = 0; i < bands; ++i) {
                        const auto pos = queues[i].pos.load(std::memory_order_relaxed);
                        const auto end = std::min(chunks, (i + 1) * (band / grain));
                        const auto next = i * (band / grain) + Queue::taken(pos);
                        if (next >= end)
                            continue;
                        size_t score = end - next;
                        if (localStealing && groups > 1 && owner(i) == home)
                            score += score / 4;
                        if (score > r) {
                            r = score;
                            lane = i;
                        }
                    }
                    if (!r)
                        break;
                    // Use the same locality-weighted estimate as the victim
                    // selection. Direction only affects work distribution.
                    // When search dominates, preserve the forward order for
                    // heavy chunks. Amortize a clock read over an entire lane.
                    reverse = r <= band / grain / 2 && ms(t0) <= 0.05 * done;
                    continue;
                }
                const size_t chunk = reverse ? limit - 1 - (ticket >> 32) : begin + uint32_t(ticket);
                // Irrevocable claim: cancellation is checked only between
                // chunks. Every j below must be processed, even after stop.
                // The flag conveys no counts or graph data.
                claimed[chunk].store(1, std::memory_order_relaxed);
                const size_t first = chunk * grain;
                const size_t end = std::min(first + grain, selected.size());
                const size_t target = reverse ? end - 1 : first;
                if (current != lane) {
                    current = lane;
                    ++loads[tid];
                    if (localStealing)
                        remote += owner(lane) != home;
                    else if (delta.nodes.size() == size_t(team))
                        remote += delta.nodes[(lane * team + bands - 1) / bands] != domains.ids[home];
                    const size_t start = lane * band;
                    const size_t past = std::min(selected.size(), start + band);
                    // A steal near the end can start at the next boundary.
                    // Undo links in reverse order before the first lookup.
                    if (target - start <= past - target) {
                        if (!lane)
                            std::fill_n(worker.head.data, headCount, Delta::none);
                        else
                            std::copy_n(delta.seeds[lane - 1], headCount, worker.head.data);
                        cursor = start;
                    } else {
                        if (delta.sparse && lane + 1 == bands)
                            std::iota(worker.head.data, worker.head.data + headCount, Delta::none);
                        else {
                            const auto *endHeads = lane + 1 == bands ? delta.scratch.get() : delta.seeds[lane];
                            std::copy_n(endHeads, headCount, worker.head.data);
                        }
                        cursor = past;
                    }
                }
                // Restore the exact prefix before searching either end. The
                // two links of an insertion record both predecessor heads.
                // Only this probe mutates its copy, after all borrowers join.
                moves += cursor < target ? target - cursor : cursor - target;
                moves += end - first - 1;
                for (size_t k = 0; k < end - first; ++k) {
                    const size_t j = reverse ? end - 1 - k : first + k;
                    while (cursor > j) {
                        const auto *pair = delta.links.get() + 2 * --cursor;
                        worker.head[pair[1].to] = pair[0].next;
                        worker.head[pair[0].to] = pair[1].next;
                    }
                    while (cursor < j)
                        worker.advance(cursor++);
                    const auto &edge = stream[selected[j]];
                    counts[j] = indexed ? worker.groupedSearch(edge) : worker.search(edge);
                    worker.resetHubs();
                    worker.work = 0;
                    ++done;
                }
            }

            jobs[tid] = done;
            remoteJobs[tid] = remote;
            advances[tid] = moves;
            timing[tid].search = ms(t0);
            worker.retire(domains, team, [&] {
                // Write only after 7/8 of the team has finished
                // and every chunk is claimed. Otherwise defer to prefix repair.
                if (nextBlock.load(std::memory_order_relaxed) >= rows.blocks.size())
                    return;
                if (nextBlock.load(std::memory_order_relaxed) ||
                    std::none_of(claimed.begin(), claimed.end(), unclaimed))
                    commitRows(tid);
            });
        }
        Helpers helpers;
        for (auto &p : domains.pools) {
            helpers.splits += p.splits;
            helpers.shared += p.shared;
            helpers.stolen += p.stolen;
            helpers.remoteCandidates += p.remoteCandidates;
            helpers.remoteBorrows += p.remoteBorrows;
            helpers.nested += p.nested;
            helpers.nestedCandidates += p.nestedCandidates;
            helpers.relayed += p.relayed;
            helpers.maxLevel = std::max(helpers.maxLevel, p.maxLevel);
        }
        double search_ms = 0;
        for (auto &t : timing)
            search_ms = std::max(search_ms, t.search);
        const size_t complete = std::find_if(claimed.begin(), claimed.end(), unclaimed) - claimed.begin();
        applied = std::min(selected.size(), complete * grain);
        if (applied != selected.size()) {
            // A timeout may leave holes. Reconstruct just the accepted
            // prefix. Existing links point only to earlier entries.
            std::fill_n(delta.scratch.get(), rows.vertices, Delta::none);
            for (size_t j = 0; j < applied; ++j) {
                const auto &e = stream[selected[j]];
                delta.scratch[e.id1] = 2 * j;
                delta.scratch[e.id2] = 2 * j + 1;
            }
        }
        if (!nextBlock.load(std::memory_order_relaxed)) {
#pragma omp parallel num_threads(threads)
            { commitRows(omp_get_thread_num()); }
        }
        size_t writers = 0;
        double first = ms(t0), last = 0;
        for (auto t : timing) {
            if (t.finish) {
                ++writers;
                first = std::min(first, t.start);
                last = std::max(last, t.finish);
            }
        }
        // Preserve the additive pipeline metric. span_ms measures the
        // complete writer interval, including overlap with search.
        double match_ms = ms(t0);
        t0 = Clock::now();
        data_graph_.edge_count_ += applied;
        uint labels = data_graph_.elabel_count_;
        if (applied && !rows.edge_labels)
            labels = std::max(labels, 1u);
        size_t sum = gf->num_positive_results_, changes = 0;
        for (size_t j = 0; j < applied; ++j) {
            const size_t i = selected[j];
            if (rows.edge_labels)
                labels = std::max(labels, stream[i].label + 1);
            sum += counts[j];
            changes += counts[j] != 0;
            if (trace.is_open())
                trace << i << ' ' << sum << ' ' << gf->num_negative_results_ << '\n';
        }
        if (applied) {
            data_graph_.elabel_count_ = labels;
            gf->num_positive_results_ = positive = sum;
            negative = gf->num_negative_results_;
            changed += changes;
            edges = selected[applied - 1] + 1;
        }
        double commit_ms = ms(t0);
        // The validation run also checks the committed graph. Prefix counts
        // alone would not reveal a wrong physical insertion position.
        if (std::getenv("PCSM_SAFE_VERIFY")) {
            size_t arcs = 0;
            for (size_t v = 0; v < rows.vertices; ++v) {
                auto off = rows.offsets.get() + v * rows.stride;
                auto &ns = data_graph_.GetNeighbors(v);
                auto &ls = data_graph_.GetNeighborLabels(v);
                auto contains = [&](uint u, uint l) {
                    auto it = std::lower_bound(ns.begin(), ns.end(), u);
                    if (it == ns.end() || *it != u || ls[it - ns.begin()] != l)
                        throw std::logic_error("committed edge or edge label mismatch");
                };
                if (ns.size() != ls.size() || !std::is_sorted(ns.begin(), ns.end()))
                    throw std::logic_error("committed row is not sorted");
                size_t degree = off[rows.stride - 1] - off[0];
                for (size_t p = off[0]; p < off[rows.stride - 1]; ++p)
                    contains(rows.targets[p], rows.edge_labels ? rows.edge_labels[p] : 0);
                for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                    contains(delta.links[p].to, delta.links[p].edge);
                    ++degree;
                }
                if (degree != ns.size())
                    throw std::logic_error("committed degree mismatch");
                arcs += degree;
            }
            if (arcs != size_t(data_graph_.NumEdges()) * 2)
                throw std::logic_error("committed edge count mismatch");
            std::cout << "Verified graph edges=" << arcs / 2 << '\n';
        }

        if (applied == selected.size())
            edges = stream.size();
        size_t alternate = 0, trained = 0, pairedSamples = 0, fallbacks = 0;
        const size_t selectors = delta.runs ? types.anchors.size() : alternatives.size();
        for (size_t i = 0; i < selectors; ++i) {
            if (trials[i].mismatch.load())
                throw std::logic_error("search kernels disagree on a sampled prefix");
            alternate += trials[i].choice.load() == 1;
            trained += trials[i].choice.load() >= 0;
            if (support.roles || delta.runs)
                pairedSamples += trials[i].done.load();
            fallbacks += trials[i].fallback.load();
        }
        const auto precision = std::cout.precision();
        std::cout << "Parallel applied=" << applied << " active="
                  << std::count_if(jobs.begin(), jobs.end(), [](auto x) { return x != 0; })
                  << " min_jobs=" << *std::min_element(jobs.begin(), jobs.end())
                  << " max_jobs=" << *std::max_element(jobs.begin(), jobs.end())
                  << " jobs=" << std::accumulate(jobs.begin(), jobs.end(), size_t{0})
                  << " head_loads=" << std::accumulate(loads.begin(), loads.end(), size_t{0})
                  << " trained=" << trained << " paired_samples=" << pairedSamples << " fallbacks=" << fallbacks
                  << " alternate=" << alternate << " head_slots=" << headCount << " partitions=" << bands
                  << " advances=" << std::accumulate(advances.begin(), advances.end(), size_t{0})
                  << " splits=" << helpers.splits << " shared=" << helpers.shared << " stolen=" << helpers.stolen
                  << " nested=" << helpers.nested << " nested_candidates=" << helpers.nestedCandidates
                  << " relayed=" << helpers.relayed << " max_level=" << helpers.maxLevel
                  << " remote_candidates=" << helpers.remoteCandidates << " remote_borrows=" << helpers.remoteBorrows
                  << " domains=" << domains.ids.size()
                  << " replica_bytes=" << index.copies.size() * rows.vertices * sizeof(uint)
                  << " remote_loads=" << std::accumulate(remoteJobs.begin(), remoteJobs.end(), size_t{0})
                  << " writers=" << writers << std::setprecision(10)
                  << " search=" << search_ms << " write=" << match_ms - search_ms
                  << " span_ms=" << std::max(0., last - first) << " begin_ms=" << first << " end_ms=" << last
                  << " algorithm=" << (routes.empty() ? "dfs" : "cycle") << " init=" << init_ms
                  << " pipeline=" << match_ms << " tail=" << commit_ms << std::setprecision(precision) << '\n';
        return;
    }
    const bool tf_mode = mode.starts_with("safe_tf");
    const bool rescan = mode.ends_with("_rescan");
    std::unique_ptr<tf::Executor> pool;
    if (tf_mode) pool = std::make_unique<tf::Executor>(threads);
    Window flags(stream, *gf, pool.get(), threads);
    std::unique_ptr<Search> search;
    if (!mode.ends_with("_outer")) {
        const char* setting = std::getenv("PCSM_SAFE_THRESHOLD");
        const size_t threshold = setting ? std::stoul(setting) : 8;
        search = std::make_unique<Search>(data_graph_,gf->query_,gf->order_vs_,threads,pool.get(),threshold,labelled);
        gf->safe_layer_ = [&](uint order, const std::vector<uint>& mapping, size_t& result) {
            result += std::min(gf->max_num_results_-result, search->count(order,mapping));
        };
    }
    ResetLayer reset{gf->safe_layer_};
    std::ofstream trace;
    if (const char* path = std::getenv("PCSM_SAFE_TRACE")) {
        trace.open(path);
        if (!trace) throw std::runtime_error("cannot open PCSM_SAFE_TRACE");
    }
    size_t applied = 0;
    auto process = [&] {
        for (size_t cursor = 0; cursor < stream.size() && !stop;) {
            size_t i = flags.firstUnsafe(cursor, rescan);
            edges += i-cursor;
            cursor = i;
            if (i == flags.end()) continue;
            const auto& e = stream[i];
            ApplyUnsafeUpdate(e);
            ++applied;
            ++cursor;
            ++edges;
            size_t pos, neg;
            gf->GetNumPositiveResults(pos);
            gf->GetNumNegativeResults(neg);
            changed += pos != positive || neg != negative;
            positive = pos;
            negative = neg;
            if (trace.is_open()) trace << i << ' ' << pos << ' ' << neg << '\n';
        }
    };
    // For repeated dispatches, corun keeps the update loop on a worker.
    // For short cycle joins the caller owns the current graph and can
    // process it directly after the single parallel classification.
    if (pool && search && (!search->cycle || rescan)) {
        tf::Taskflow driver;
        driver.emplace(process);
        pool->run(driver).get();
    } else process();
    if (search) std::cout << "Search forks=" << search->forks
                          << " items=" << search->parallel_items
                          << " cycles=" << search->joined << " retries=" << search->retries << '\n';
    std::cout << "Safe windows=" << flags.calls << " tested=" << flags.tested
              << " applied=" << applied << " classify_ms=" << flags.ms << '\n';
}
