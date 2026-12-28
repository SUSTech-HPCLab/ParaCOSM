#pragma once

#include "graph_storage/graph.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <numeric>
#include <omp.h>
#include <span>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace paracosm::safe_update {

// Label projection, packed adjacency and immutable per-worker views.
// Advise only full pages owned by this allocation. Ordinary pages work too.
inline void largePages(uint *data, size_t n) {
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

} // namespace paracosm::safe_update
