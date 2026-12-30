#pragma once
#include "matching_executor/matching.h"
#include <array>
#include <map>
#include <omp.h>
#include <stdexcept>

// The dynamic DCS and the read-only insertion-batch DCS share the same
// directed query anchors. Reverse and same-label orientations are distinct.
class IndexedMatching : public matching {
public:
    enum class Shape { Tree, Dag, Cover, Local };
    using Anchor = std::pair<uint, uint>;
    using Orders = std::vector<std::vector<uint>>;
    const Shape shape;

    IndexedMatching(Shape kind, Graph& q, Graph& g, size_t max_results, bool prep,
                    bool enumerate, bool homo)
        : matching(q, g, max_results, prep, enumerate, homo), shape(kind) {
        for (uint u = 0; u < q.NumVertices(); ++u) {
            const auto& neighbors = q.GetNeighbors(u);
            for (size_t i = 0; i < neighbors.size(); ++i) {
                const uint v = neighbors[i];
                anchors_[{q.GetVertexLabel(u), q.GetNeighborLabels(u)[i],
                          q.GetVertexLabel(v)}].emplace_back(u, v);
            }
        }
    }

    bool Classify(uint x, uint y, uint label) override { return SafeClassify(x, y, label); }

    bool neighborhood() const { return shape == Shape::Cover || shape == Shape::Local; }

    const char* shapeName() const {
        switch (shape) {
        case Shape::Tree: return "tree";
        case Shape::Dag: return "dag";
        case Shape::Cover: return "cover";
        case Shape::Local: return "local";
        }
        throw std::logic_error("invalid index shape");
    }

    // Native mutable indexes are not initialized by PrepareSafeQuery.
    bool SafeClassify(uint x, uint y, uint label) const {
        return anchors(x, y, label).empty();
    }

    // Compile a connected order per undirected anchor. DCS construction is
    // charged to incremental matching, after stable insertion filtering.
    void PrepareSafeQuery() {
        if (query_.NumVertices() < 3 || query_.NumVertices() > 32 || !query_.NumEdges())
            throw std::invalid_argument("indexed Safe Update requires 3-32 connected vertices");
        orders_.clear();
        for (uint u = 0; u < query_.NumVertices(); ++u)
            for (uint v : query_.GetNeighbors(u)) {
                if (u == v) throw std::invalid_argument("query has a self-loop");
                if (u > v) continue;
                auto& order = orders_.emplace_back(std::initializer_list<uint>{u, v});
                if (shape == Shape::Cover && query_.GetDegree(u) > query_.GetDegree(v))
                    std::swap(order[0], order[1]);
                uint bound = (1u << u) | (1u << v);
                while (order.size() < query_.NumVertices()) {
                    std::pair<uint, uint> best{};
                    uint next = NOT_EXIST;
                    for (uint w = 0; w < query_.NumVertices(); ++w) {
                        if (bound & (1u << w)) continue;
                        uint links = 0;
                        for (uint n : query_.GetNeighbors(w)) links += (bound >> n) & 1u;
                        std::pair<uint, uint> score{links, query_.GetDegree(w)};
                        // Finish the CaLiG core before independent leaves.
                        // Close multi-parent intersections immediately: a
                        // delayed shell constraint can open a large product.
                        if (shape == Shape::Local && links >= 2 && links == query_.GetDegree(w))
                            score.second += 32;
                        if (links && score > best) {
                            best = score;
                            next = w;
                        }
                    }
                    if (next == NOT_EXIST) throw std::invalid_argument("disconnected query");
                    order.push_back(next);
                    bound |= 1u << next;
                }
            }
    }

    const Orders& SafeOrders() const { return orders_; }

protected:
    // Preserve the native root heuristic (including directed multiplicity
    // for equal labels), but count each data edge in one parallel pass.
    std::vector<std::vector<size_t>> edgeFrequencies(uint& root, size_t threads) const {
        using Key = std::array<uint, 3>;
        const size_t vl = data_.NumVLabels(), el = data_.NumELabels();
        const bool dense = vl && vl <= 256 && el && el <= 65536 / (vl * vl);
        const auto code = [vl](uint a, uint e, uint b) { return (e * vl + a) * vl + b; };
        std::vector<uint> lookup(dense ? vl * vl * el : 0, NOT_EXIST);
        std::map<Key, uint> sparse;
        uint slot = 0;
        for (const auto& [key, edges] : anchors_) {
            const auto [a, e, b] = key;
            if (!dense) sparse.emplace(key, slot);
            else if (a < vl && e < el && b < vl) lookup[code(a, e, b)] = slot;
            ++slot;
        }
        const auto width = anchors_.size() + 8;
        std::vector<size_t> counts(threads * width);
        const auto& labels = data_.vlabels_;
#pragma omp parallel num_threads(threads)
        {
            auto* local = counts.data() + omp_get_thread_num() * width;
#pragma omp for schedule(static, 1024)
            for (size_t x = 0; x < labels.size(); ++x) {
                const uint a = labels[x];
                if (a == NOT_EXIST) continue;
                const auto& ns = data_.GetNeighbors(x);
                const auto& es = data_.GetNeighborLabels(x);
                for (size_t j = 0; j < ns.size(); ++j) {
                    const uint b = labels[ns[j]];
                    if (b == NOT_EXIST) continue;
                    if (dense) {
                        const uint id = lookup[code(a, es[j], b)];
                        if (id != NOT_EXIST) ++local[id];
                    } else {
                        auto it = sparse.find({a, es[j], b});
                        if (it != sparse.end()) ++local[it->second];
                    }
                }
            }
        }
        std::vector<std::vector<size_t>> freq(query_.NumVertices(),
                                             std::vector<size_t>(query_.NumVertices()));
        slot = 0;
        for (const auto& [key, edges] : anchors_) {
            size_t sum = 0;
            for (size_t t = 0; t < threads; ++t) sum += counts[t * width + slot];
            for (auto [u, v] : edges) freq[u][v] = sum;
            ++slot;
        }
        size_t best = SIZE_MAX;
        uint a = 0, b = 0;
        for (uint u = 0; u < query_.NumVertices(); ++u)
            for (uint v : query_.GetNeighbors(u))
                if (u < v && freq[u][v] < best) {
                    a = u;
                    b = v;
                    best = freq[u][v];
                }
        const uint la = query_.GetVertexLabel(a), lb = query_.GetVertexLabel(b);
        size_t na = 0, nb = 0;
#pragma omp parallel for num_threads(threads) reduction(+ : na, nb)
        for (size_t x = 0; x < labels.size(); ++x) {
            na += labels[x] == la;
            nb += labels[x] == lb;
        }
        root = na < nb || (na == nb && query_.GetDegree(a) > query_.GetDegree(b)) ? a : b;
        return freq;
    }

    const std::vector<Anchor>& anchors(uint x, uint y, uint label) const {
        const auto it = anchors_.find({data_.GetVertexLabel(x), label, data_.GetVertexLabel(y)});
        static const std::vector<Anchor> empty;
        return it == anchors_.end() ? empty : it->second;
    }

private:
    std::map<std::array<uint, 3>, std::vector<Anchor>> anchors_;
    Orders orders_;
};
