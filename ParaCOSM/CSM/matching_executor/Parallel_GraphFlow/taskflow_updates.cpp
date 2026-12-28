#include "matching_executor/Parallel_GraphFlow/parallel_graphflow.h"
#include <algorithm>
#include <array>
#include <memory>
#include <utility>
#include <type_traits>

#ifdef __linux__
#include <sys/mman.h>
#endif

namespace {
// Large temporary arrays are filled in parallel. Request transparent huge
// pages on Linux to reduce page faults and TLB pressure, with normal heap fallback.
template<typename T>
class Scratch {
    std::unique_ptr<T[]> heap;
    T* ptr = nullptr;
    size_t bytes = 0;
public:
    explicit Scratch(size_t count = 0) {
        static_assert(std::is_trivial_v<T>);
        if (!count) return;
#if defined(__linux__) && defined(MADV_HUGEPAGE)
        if (count*sizeof(T) >= (2u<<20)) {
            auto size = count*sizeof(T);
            void* mem = mmap(nullptr, size, PROT_READ|PROT_WRITE,
                             MAP_PRIVATE|MAP_ANONYMOUS, -1, 0);
            if (mem != MAP_FAILED) {
                madvise(mem, size, MADV_HUGEPAGE);
                ptr = ::new (mem) T[count];
                bytes = size;
                return;
            }
        }
#endif
        heap.reset(new T[count]);
        ptr = heap.get();
    }
    ~Scratch() {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
        if (bytes) munmap(ptr, bytes);
#endif
    }
    T* get() const { return ptr; }
    explicit operator bool() const { return ptr; }
    T& operator[](size_t i) const { return ptr[i]; }
};

struct BackEdge {
    uint parent, label;
};
struct Step {
    uint label;
    std::vector<BackEdge> back;
};
using Plan = std::vector<Step>;
constexpr size_t max_vertices = 32;
using Mapping = std::array<uint, max_vertices>;

// For a simple cycle, removing its anchor leaves a path. Walk from both
// endpoints and join the two partial paths on their shared middle vertex.
struct Hop { uint vertex_label, edge_label; };
using Route = std::vector<Hop>;

Route cycle_route(const Graph& query, uint a, uint b) {
    if (query.NumVertices() < 6 || query.NumVertices() > 10) return {};
    for (uint u = 0; u < query.NumVertices(); ++u)
        if (query.GetDegree(u) != 2) return {};
    Route route;
    uint prev = b, at = a;
    while (at != b && route.size() < query.NumVertices()) {
        auto& nbr = query.GetNeighbors(at);
        const uint k = nbr[0] == prev ? 1 : 0;
        route.push_back({query.GetVertexLabel(nbr[k]), query.GetNeighborLabels(at)[k]});
        prev = at;
        at = nbr[k];
    }
    return route.size()+1 == query.NumVertices() ? route : Route{};
}

struct JoinBuffer {
    struct Prefix {
        uint mid;
        std::array<uint, 3> interior;
        int next;
    };
    static constexpr uint buckets = 4096;
    static constexpr size_t max_prefixes = 65536;
    std::array<int, buckets> head;
    std::vector<Prefix> prefixes;
    JoinBuffer() { head.fill(-1); }

    void clear() {
        for (auto& p : prefixes) head[p.mid % buckets] = -1;
        prefixes.clear();
    }
};

// For large searches, group each row by target label, preserving ID order
// within each group. Short queries use the original rows without this copy.
struct Arc { uint to, label, time; };
struct Neighbor { uint to, time; };
struct Row {
    const Neighbor* packed;
    size_t size;
    const uint *ids, *labels, *times;
    Arc operator[](size_t i) const {
        if (packed) return {packed[i].to, labels ? labels[i] : 0, packed[i].time};
        return {ids[i], labels[i], times ? times[i] : 0};
    }
};

struct Adjacency {
    const Graph& graph;
    const std::vector<uint*>& times;
    const size_t stride;
    Scratch<uint> offsets;
    Scratch<Neighbor> arcs;
    Scratch<uint> edge_labels;

    Adjacency(const Graph& g, const std::vector<uint*>& stamps, size_t capacity, bool labeled)
        : graph(g), times(stamps), stride(size_t(g.NumVLabels())+1),
          offsets(capacity ? stride*g.NumVertices() : 0), arcs(capacity),
          edge_labels(labeled ? capacity : 0) {}

    void pack(uint v) {
        auto* ends = offsets.get()+stride*v;
        uint pos[16]{};
        const auto& ids = graph.GetNeighbors(v);
        const auto& labels = graph.GetNeighborLabels(v);
        for (uint w : ids) ++pos[graph.vlabels_[w]];
        for (size_t l = 0; l+1 < stride; ++l) {
            ends[l+1] = ends[l]+pos[l];
            pos[l] = ends[l];
        }
        for (size_t i = 0; i < ids.size(); ++i) {
            const uint w = ids[i];
            const uint dst = pos[graph.vlabels_[w]]++;
            arcs[dst] = {w, times[v] ? times[v][i] : 0};
            if (edge_labels) edge_labels[dst] = labels[i];
        }
    }

    Row get(uint v, uint label) const {
        if (offsets) {
            if (label >= stride-1) return {};
            const uint* p = offsets.get()+stride*v+label;
            return {arcs.get()+p[0], p[1]-p[0], nullptr, edge_labels ? edge_labels.get()+p[0] : nullptr, nullptr};
        }
        const auto& ids = graph.GetNeighbors(v);
        return {nullptr, ids.size(), ids.data(), graph.GetNeighborLabels(v).data(), times[v]};
    }
};

struct CycleSearch {
    const Graph& graph;
    const Adjacency& index;
    const Route& route;
    JoinBuffer& buf;
    uint time, a, b;
    size_t limit;
    size_t matches = 0;
    std::array<uint, 5> walk{};

    template<bool left>
    void visit(uint from, size_t depth) {
        const size_t split = route.size()/2;
        const size_t hop = left ? depth : route.size()-1-depth;
        const uint want = route[left ? hop : hop-1].vertex_label;
        const Row row = index.get(from, want);
        for (size_t k = 0; k < row.size; ++k) {
            if (matches == limit || buf.prefixes.size() == JoinBuffer::max_prefixes) return;
            const auto [v, label, stamp] = row[k];
            if (v == a || v == b || (!row.packed && graph.vlabels_[v] != want) ||
                label != route[hop].edge_label || stamp > time) continue;
            if (std::find(walk.begin(), walk.begin()+depth, v) != walk.begin()+depth) continue;
            if (left ? hop+1 != split : hop != split) {
                walk[depth] = v;
                visit<left>(v, depth+1);
                continue;
            }
            int& head = buf.head[v % JoinBuffer::buckets];
            if constexpr (left) {
                buf.prefixes.push_back({v, {walk[0],walk[1],walk[2]}, head});
                head = int(buf.prefixes.size())-1;
            } else {
                for (int j = head; j != -1; j = buf.prefixes[j].next) {
                    const auto& p = buf.prefixes[j];
                    if (p.mid != v) continue;
                    bool disjoint = true;
                    for (size_t i = 0; i+1 < split; ++i)
                        if (std::find(walk.begin(), walk.begin()+depth, p.interior[i]) != walk.begin()+depth)
                            disjoint = false;
                    if (disjoint && ++matches == limit) return;
                }
            }
        }
    }

    // The packed, zero-edge-label case needs no label reads inside the loop.
    // Split the seven non-anchor edges into three and four hops.
    // The two interior vertices on the left must differ from all three
    // interior vertices on the right. Adjacent IDs differ on simple graphs.
    template<int depth, bool left>
    inline void visit8(uint from) {
        constexpr int hop = left ? depth : 6-depth;
        const uint want = route[left ? hop : hop-1].vertex_label;
        const auto* off = index.offsets.get()+index.stride*from+want;
        const Neighbor* end = index.arcs.get()+off[1];
        for (auto p = index.arcs.get()+off[0]; p != end; ++p) {
            const uint v = p->to;
            if (p->time > time ||
                v == a || v == b || (depth > 0 && v == walk[0]) ||
                (depth > 1 && v == walk[1]) || (depth > 2 && v == walk[2])) continue;
            if constexpr (depth < (left ? 2 : 3)) {
                walk[depth] = v;
                visit8<depth+1,left>(v);
                if (matches == limit || buf.prefixes.size() == JoinBuffer::max_prefixes) return;
            } else {
                int& head = buf.head[v % JoinBuffer::buckets];
                if constexpr (left) {
                    buf.prefixes.push_back({v, {walk[0],walk[1],0}, head});
                    head = int(buf.prefixes.size())-1;
                    if (buf.prefixes.size() == JoinBuffer::max_prefixes) return;
                } else {
                    for (int j = head; j != -1; j = buf.prefixes[j].next) {
                        const auto& x = buf.prefixes[j];
                        const uint u = x.interior[0], w = x.interior[1];
                        if (x.mid == v && u != walk[0] && u != walk[1] && u != walk[2] &&
                            w != walk[0] && w != walk[1] && w != walk[2] && ++matches == limit) return;
                    }
                }
            }
        }
    }

    bool run() {
        if (route.size() == 7 && index.offsets && !index.edge_labels) {
            visit8<0,true>(a);
            bool fits = buf.prefixes.size() < JoinBuffer::max_prefixes;
            if (fits && !buf.prefixes.empty()) visit8<0,false>(b);
            buf.clear();
            return fits;
        }
        visit<true>(a, 0);
        bool fits = buf.prefixes.size() < JoinBuffer::max_prefixes;
        if (fits && !buf.prefixes.empty()) visit<false>(b, 0);
        buf.clear();
        return fits;
    }
};

// A match belongs to its latest inserted edge. The other edges must be
// visible at that edge's time, even when workers execute out of order.
struct Search {
    const Graph& graph;
    const Adjacency& index;
    const Plan& plan;
    uint time;
    Mapping path;

    bool visible(uint from, uint to, uint label) const {
        const Row row = index.get(from, graph.vlabels_[to]);
        size_t lo = 0, hi = row.size;
        while (lo < hi) {
            const size_t mid = (lo+hi)/2;
            const auto arc = row[mid];
            if (arc.to == to) return arc.time <= time && arc.label == label;
            if (arc.to < to) lo = mid+1;
            else hi = mid;
        }
        return false;
    }

    size_t extend(size_t depth, size_t limit) {
        if (depth == plan.size()) return 1;
        const auto& step = plan[depth];
        auto pivot = step.back.front();
        Row row = index.get(path[pivot.parent], step.label);
        for (size_t i = 1; i < step.back.size(); ++i) {
            auto b = step.back[i];
            Row alt = index.get(path[b.parent], step.label);
            if (alt.size < row.size) {
                pivot = b;
                row = alt;
            }
        }
        size_t matches = 0;
        for (size_t k = 0; k < row.size; ++k) {
            const auto [v, label, stamp] = row[k];
            if ((!row.packed && graph.vlabels_[v] != step.label) ||
                label != pivot.label || stamp > time) continue;
            if (std::find(path.begin(), path.begin()+depth, v) != path.begin()+depth) continue;
            bool ok = true;
            for (auto b : step.back) {
                if (b.parent != pivot.parent && !visible(path[b.parent], v, b.label)) {
                    ok = false;
                    break;
                }
            }
            if (!ok) continue;
            path[depth] = v;
            matches += extend(depth+1, limit-matches);
            if (matches == limit) break;
        }
        return matches;
    }
};
}

bool Parallel_Graphflow::TaskflowInsertions(size_t& changed, std::atomic_bool& stop) {
    const auto& stream = data_.updates_vec_;
    const size_t n = stream.size();
    if (n == 0) return true;
    if (order_vs_.empty() || query_.NumVertices() < 2 || homomorphism_ ||
        print_enumeration_results_ || query_.NumVertices() > max_vertices ||
        n > UINT_MAX / 2 || !NUMTHREAD || stop) return false;
    for (const auto& e : stream)
        if (e.type != 'e' || !e.is_add || e.id1 == e.id2 ||
            e.id1 >= data_.NumVertices() || e.id2 >= data_.NumVertices() ||
            data_.vlabels_[e.id1] == NOT_EXIST || data_.vlabels_[e.id2] == NOT_EXIST) return false;

    // Compile each anchored matching order to depth indices and required labels.
    std::vector<Plan> plans;
    std::vector<Route> routes, reversed;
    for (const auto& order : order_vs_) {
        routes.push_back(cycle_route(query_, order[0], order[1]));
        if (std::any_of(routes.back().begin(), routes.back().end(),
                        [&](Hop hop) { return hop.vertex_label >= data_.NumVLabels(); }))
            routes.back().clear();
        reversed.push_back(routes.back().size() == 7
            ? cycle_route(query_, order[1], order[0]) : Route{});
        Plan plan;
        for (auto u : order) {
            Step step{query_.GetVertexLabel(u), {}};
            const auto& nbr = query_.GetNeighbors(u);
            for (uint d = 0; d < plan.size(); ++d) {
                auto it = std::lower_bound(nbr.begin(), nbr.end(), order[d]);
                if (it != nbr.end() && *it == order[d])
                    step.back.push_back({d, query_.GetNeighborLabels(u)[it - nbr.begin()]});
            }
            if (!plan.empty() && step.back.empty()) return false;
            plan.push_back(std::move(step));
        }
        plans.push_back(std::move(plan));
    }

    const size_t vertices = data_.NumVertices();
    std::vector<uint> head(vertices, UINT_MAX), next(2*n), pending(vertices);
    uint edge_mask = 0;
    for (size_t i = n; i-- > 0;) {
        const auto& e = stream[i];
        edge_mask |= e.label;
        ++pending[e.id1];
        ++pending[e.id2];
        next[2*i] = std::exchange(head[e.id1], 2*i);
        next[2*i+1] = std::exchange(head[e.id2], 2*i+1);
    }
    // Only modified rows need stamps. Reserve one flat allocation, including
    // room for all incoming incidences, so disjoint tasks never reallocate it.
    std::vector<uint*> times(vertices);
    const size_t capacity = 2*(size_t(data_.NumEdges())+n);
    Scratch<uint> storage(capacity);
    const bool labeled = edge_mask || query_.NumELabels() > 1 || data_.NumELabels() > 1;
    const bool packed = query_.NumVertices() >= 7 && data_.NumVLabels() > 0 &&
                        data_.NumVLabels() <= 16 && capacity <= UINT_MAX;
    Adjacency index(data_, times, packed ? capacity : 0, labeled);
    // One prefix per block. Compute the individual row positions on the
    // owning worker to avoid serially touching the entire packed index.
    constexpr size_t block = 512;
    std::vector<size_t> starts;
    size_t used = 0;
    for (size_t v = 0; v < vertices; ++v) {
        if (v % block == 0) starts.push_back(used);
        if (index.offsets || pending[v]) used += data_.GetDegree(v) + pending[v];
    }
    std::vector<uint8_t> inserted(n);
    tf::Executor executor(NUMTHREAD);
    tf::Taskflow flow;
    for (size_t start = 0; start < vertices; start += block) {
        flow.emplace([&, start] {
            size_t offset = starts[start/block];
            for (size_t v = start; v < std::min(vertices, start+block); ++v) {
                if (!index.offsets && !pending[v]) continue;
                const size_t row_size = data_.GetDegree(v) + pending[v];
                if (pending[v]) {
                    times[v] = storage.get() + offset;
                    data_.InsertRow(v, head, next, times[v], inserted);
                }
                if (index.offsets) {
                    index.offsets[v*index.stride] = uint(offset);
                    index.pack(v);
                }
                offset += row_size;
            }
        });
    }
    executor.run(flow).get();
    uint labels = 0;
    size_t added = 0;
    for (size_t i = 0; i < n; ++i) if (inserted[i]) {
        labels = std::max(labels, stream[i].label+1);
        ++added;
    }
    data_.FinishInsertions(added, labels);

    flow.clear();
    std::vector<size_t> results(n);
    const bool has_cycle = std::any_of(routes.begin(), routes.end(),
                                       [](const auto& r) { return !r.empty(); });
    std::vector<JoinBuffer> buffers(has_cycle ? NUMTHREAD : 0);
    // Short searches need fewer scheduling operations per batch.
    const size_t grain = has_cycle ? 128 : (query_.NumVertices() < 7 ? 256 : 16);
    for (size_t start = 0; start < n; start += grain) {
        flow.emplace([&, start] {
            for (size_t i = start; i < std::min(n, start+grain) && !stop; ++i) {
                if (!inserted[i]) continue;
                const auto& e = stream[i];
                for (size_t j = 0; j < plans.size(); ++j) {
                    const auto& plan = plans[j];
                    if (plan[1].back.front().label != e.label) continue;
                    for (int flip = 0; flip < 2 && results[i] < max_num_results_; ++flip) {
                        const uint a = flip ? e.id2 : e.id1;
                        const uint b = flip ? e.id1 : e.id2;
                        if (data_.vlabels_[a] != plan[0].label || data_.vlabels_[b] != plan[1].label)
                            continue;
                        if (!routes[j].empty()) {
                            bool swap = false;
                            if (index.offsets && routes[j].size() == 7) {
                                const auto left = index.get(a, routes[j][0].vertex_label).size;
                                const auto right = index.get(b, routes[j][5].vertex_label).size;
                                if (left == 0 || right == 0) continue;
                                // Send the smaller first frontier down the longer (four-hop) arm.
                                swap = left < right;
                            }
                            CycleSearch join{data_, index, swap ? reversed[j] : routes[j],
                                             buffers[executor.this_worker_id()], uint(i+1),
                                             swap ? b : a, swap ? a : b, max_num_results_-results[i]};
                            if (join.run()) {
                                results[i] += join.matches;
                                continue;
                            }
                        }
                        Search search{data_, index, plan, uint(i+1), {a,b}};
                        results[i] += search.extend(2, max_num_results_ - results[i]);
                    }
                }
            }
        });
    }
    executor.run(flow).get();
    for (size_t result : results) {
        num_positive_results_ += result;
        changed += result != 0;
    }
    return true;
}
