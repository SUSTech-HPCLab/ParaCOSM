#pragma once

#include "delta.hpp"
#include "matching_executor/indexed_matching.h"

namespace paracosm::safe_update {

// A compact, read-only DCS for a fixed insertion stream. The spanning tree
// (TurboFlux) or the entire oriented query (SymBi) determines the supports.
// d1[u,v] requires one d1 witness for each parent. d2[u,v] additionally
// requires one d2 witness for each child. Witnesses need not be distinct.
// Evaluate on base + all selected insertions: every actual prefix embedding
// survives both sweeps by induction. Presence is NEVER a join test. All
// positive edge tests still read the exact prefix via the worker's heads.
class CandidateDAG {
    struct Relation { uint role, label, edge, slot; };
    std::array<std::vector<Relation>, 32> parents, children;
    std::vector<uint> order;

public:
    CandidateDAG(const Graph& q, const Rows& rows, IndexedMatching::Shape shape) {
        uint root = 0;
        for (uint u = 1; u < q.NumVertices(); ++u)
            if (q.GetDegree(u) > q.GetDegree(root)) root = u;
        order.push_back(root);
        uint seen = 1u << root, done = 0;
        auto relation = [&](uint from, uint to, uint edge) {
            const uint label = q.GetVertexLabel(to);
            return Relation{to, label, edge, rows.runs ?
                rows.runs->code(q.GetVertexLabel(from), label, edge) : 0};
        };
        for (size_t i = 0; i < order.size(); ++i) {
            const uint u = order[i];
            done |= 1u << u;
            const auto& neighbors = q.GetNeighbors(u);
            for (size_t j = 0; j < neighbors.size(); ++j) {
                const uint v = neighbors[j], bit = 1u << v;
                if (done & bit) continue;
                if (!(seen & bit)) {
                    seen |= bit;
                    order.push_back(v);
                } else if (shape == IndexedMatching::Shape::Tree) continue;
                const uint e = q.GetNeighborLabels(u)[j];
                children[u].push_back(relation(u, v, e));
                parents[v].push_back(relation(v, u, e));
            }
        }
        if (order.size() != q.NumVertices()) throw std::invalid_argument("disconnected query");
    }

    std::unique_ptr<uint[]> build(const Rows& rows, const Delta& delta,
                                  const Graph& q, size_t threads) const {
        const auto n = rows.vertices;
        // Separate columns allow parallel writes to the current role
        // without modifying any cache word being read as a dependency.
        std::unique_ptr<uint8_t[]> valid(new uint8_t[order.size() * n]);
        std::unique_ptr<uint[]> result(new uint[n]);
        auto supported = [&](uint v, const Relation& r) {
            const auto* column = valid.get() + r.role * n;
            auto test = [&](uint w) { return column[w] != 0; };
            return witness(rows, delta, v, r, test);
        };
#pragma omp parallel num_threads(threads)
        {
            for (size_t pass = 0; pass < 2 * order.size(); ++pass) {
                const bool top = pass < order.size();
                const uint u = order[top ? pass : 2 * order.size() - 1 - pass];
                const auto& needs = top ? parents[u] : children[u];
                if (!top && needs.empty()) continue;
                auto* col = valid.get() + u * n;
                const uint label = q.GetVertexLabel(u);
                // The implicit barrier publishes this column before dependents.
#pragma omp for schedule(static, 4096)
                for (size_t v = 0; v < n; ++v) {
                    bool keep = top ? rows.labels[v] == label : col[v] != 0;
                    if (keep)
                        for (const auto& r : needs)
                            if (!supported(v, r)) { keep = false; break; }
                    col[v] = keep;
                }
            }
#pragma omp for schedule(static)
            for (size_t v = 0; v < n; ++v) {
                uint mask = 0;
                for (size_t u = 0; u < order.size(); ++u)
                    mask |= uint(valid[u * n + v]) << u;
                result[v] = mask;
            }
        }
        return result;
    }

    std::unique_ptr<uint[]> buildPacked(const Rows& rows, const Delta& delta,
                                        const Graph& q, size_t threads) const {
        const auto n = rows.vertices;
        // Store candidate columns as bitsets, one word per 64 vertices.
        // First prune by labels and, where available, required edge types.
        const size_t words = (n + 63) / 64;
        std::unique_ptr<uint64_t[]> valid(new uint64_t[order.size() * words]);
        std::unique_ptr<uint[]> result(new uint[n]);
        std::array<uint, 256> byLabel{};
        std::array<uint, 32> needs{};
        const bool typed = rows.runs && rows.runs->vl == 1;
        for (auto u : order) {
            const uint label = q.GetVertexLabel(u);
            if (label < byLabel.size()) byLabel[label] |= 1u << u;
            if (typed) needs[u] = rows.runs->roles[u].need;
        }
        auto supported = [&](uint v, const Relation& r) {
            const auto* column = valid.get() + r.role * words;
            auto test = [&](uint w) { return (column[w / 64] >> (w % 64)) & 1; };
            return witness(rows, delta, v, r, test);
        };
#pragma omp parallel num_threads(threads)
        {
#pragma omp for schedule(static, 64)
            for (size_t block = 0; block < words; ++block) {
                std::array<uint64_t, 32> bits{};
                for (size_t v = block * 64; v < std::min(n, (block + 1) * 64); ++v) {
                    const uint label = rows.labels[v];
                    uint possible = 0;
                    if (label < byLabel.size()) possible = byLabel[label];
                    else
                        for (auto u : order)
                            if (q.GetVertexLabel(u) == label) possible |= 1u << u;
                    if (typed && !rows.masks[v]) possible = 0;
                    for (uint m = possible; m; m &= m - 1) {
                        const uint u = std::countr_zero(m);
                        if (typed && (rows.masks[v] & needs[u]) != needs[u])
                            possible &= ~(1u << u);
                        else
                            bits[u] |= uint64_t(1) << (v % 64);
                    }
                    result[v] = possible;
                }
                for (size_t u = 0; u < order.size(); ++u)
                    valid[u * words + block] = bits[u];
            }
            for (size_t pass = 0; pass < 2 * order.size(); ++pass) {
                const bool top = pass < order.size();
                const uint u = order[top ? pass : 2 * order.size() - 1 - pass];
                const auto& constraints = top ? parents[u] : children[u];
                if (constraints.empty()) continue;
                auto* col = valid.get() + u * words;
                // Write whole words. Readers access only earlier columns.
#pragma omp for schedule(static, 64)
                for (size_t block = 0; block < words; ++block) {
                    uint64_t keep = col[block];
                    for (auto m = keep; m; m &= m - 1) {
                        const uint bit = std::countr_zero(m);
                        const uint v = block * 64 + bit;
                        for (const auto& r : constraints)
                            if (!supported(v, r)) {
                                result[v] &= ~(1u << u);
                                keep &= ~(uint64_t(1) << bit);
                                break;
                            }
                    }
                    col[block] = keep;
                }
            }
        }
        return result;
    }

private:
    template<class Contains>
    static bool witness(const Rows& rows, const Delta& delta, uint v,
                        const Relation& r, Contains test) {
        if (rows.runs) {
            for (uint w : rows.neighbors(v, r.slot))
                if (test(w)) return true;
        } else {
            for (const auto& w : rows.range(v, r.label))
                if (test(w) && rows.edgeLabel(&w) == r.edge) return true;
        }
        for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
            const auto& link = delta.links[p];
            if (link.edge == r.edge && test(link.to)) return true;
        }
        return false;
    }
};

} // namespace paracosm::safe_update
