#pragma once

#include "prepare.hpp"

namespace paracosm::safe_update {

// Costs depend on the number of relevant insertions after duplicate
// elimination. Optional full columns cost O(vertices * query size).
// Typed one-label joins already refine domains on their own.
struct Policy {
    bool columns = false, skew = false, factored = false;
    bool ring = false, deep = false;

    // Peel one layer of leaves at a time. A single remaining cycle of
    // at least four vertices can have a three-role path suffix. Long
    // branches can also amortize maintaining small terminal summaries.
    void inspectCycle(const Graph &q) {
        std::array<uint, 32> neighbors{};
        uint pending = 0;
        for (uint i = 0; i < q.NumVertices(); ++i) {
            pending |= 1u << i;
            for (uint j : q.GetNeighbors(i))
                neighbors[i] |= 1u << j;
        }
        uint depth = 0;
        while (pending) {
            uint leaves = 0;
            for (uint m = pending; m; m &= m - 1) {
                uint i = std::countr_zero(m);
                if (std::has_single_bit(neighbors[i] & pending))
                    leaves |= 1u << i;
            }
            if (!leaves)
                break;
            pending ^= leaves;
            ++depth;
        }
        ring = std::popcount(pending) >= 4;
        deep = depth >= 4 && q.NumVertices() >= 8;
    }
    static bool localConflicts(const Graph &q) {
        for (uint i = 0; i < q.NumVertices(); ++i)
            for (uint j = 0; j < i; ++j) {
                if (q.GetVertexLabel(i) != q.GetVertexLabel(j))
                    continue;
                auto adjacent = [&](uint a, uint b) {
                    const auto &ns = q.GetNeighbors(a);
                    return std::find(ns.begin(), ns.end(), b) != ns.end();
                };
                if (!adjacent(i, j) &&
                    !(q.GetDegree(i) == 1 && adjacent(j, q.GetNeighbors(i).front())) &&
                    !(q.GetDegree(j) == 1 && adjacent(i, q.GetNeighbors(j).front())))
                    return false;
            }
        return true;
    }

    Policy(const Graph &q, const Rows &rows, const PreparedQuery &plan, bool projected,
           const Delta &delta, size_t n) {
        if (!n)
            return;
        const bool tree = q.NumEdges() + 1 == q.NumVertices();
        const bool typed = rows.runs && rows.runs->vl == 1;
        const bool grouped = plan.indexed && projected;
        factored = tree && ((rows.runs && !typed) || (grouped && localConflicts(q)));
        if (grouped && q.NumEdges() == q.NumVertices())
            inspectCycle(q);
        if (grouped && n >= 4096) {
            // Sample actual update endpoints. A large maximum relative
            // to the mean warrants finer tickets and early heavy claims.
            uint64_t sum = 0, peak = 0, samples = 0;
            for (size_t j = 0; j < n; j += (n + 2047) / 2048) {
                const auto *pair = delta.links.get() + 2 * j;
                const uint64_t weight = uint64_t(rows.data.GetDegree(pair[0].to)) +
                                        rows.data.GetDegree(pair[1].to);
                peak = std::max(peak, weight);
                sum += weight;
                ++samples;
            }
            skew = peak * samples > 8 * sum;
        }
        // Short streams, cheap factors and narrow typed rows rarely
        // amortize an extra sweep. Complex joins on one vertex label
        // can use the extra propagation before the typed refinement.
        if (factored || n < rows.vertices / 128 || !plan.routes.empty())
            return;
        columns = typed ? (!tree && rows.runs->maxWidth >= 5 && n >= rows.vertices / 8)
                        : rows.runs ? (!tree && n >= rows.vertices / 32)
                                    : (!tree || q.NumVertices() >= 8);
    }
    Policy() = default;
};

} // namespace paracosm::safe_update
