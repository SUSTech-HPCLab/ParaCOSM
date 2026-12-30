#pragma once

#include "delta.hpp"
#include <array>
#include <bit>

namespace paracosm::safe_update {

// A bounded alternative to the two-path join for chorded and longer
// cycles. Enumerate *possible* tuples on the union graph. A tuple has no
// weight until every core constraint is satisfied in the worker's prefix.
template<uint N>
struct SparseCore {
    using Tuple = std::array<uint, N>;
    static constexpr size_t maxTuples = 1u << 18;
    static constexpr uint none = UINT32_MAX;
    struct Edge {
        uint left, right, slot;
    };
    std::vector<Tuple> tuples;
    std::vector<Edge> edges;
    std::array<std::vector<uint>, N> first, next;

    template<class Tree, class Columns>
    bool build(const Tree &tree, const Columns &columns, const Rows &rows, const Delta &delta,
               size_t budget) {
        auto column = [&](uint i) -> const auto & { return columns[tree.nodes[i].column]; };
        auto width = [&](uint i, uint j) { return column(i).maximum[tree.edge(i, j)]; };
        Tuple order{}, parents{}, path{};
        uint done = 0, count = 0;
        // Prefer low fanout, with several already bound neighbors.
        while (done != tree.core) {
            uint best = N, prev = N;
            size_t cost = SIZE_MAX;
            for (uint m = tree.core ^ done; m; m &= m - 1) {
                const uint i = std::countr_zero(m);
                uint adjacent = tree.adjacent[i] & done;
                if (done && !adjacent)
                    continue;
                size_t visits = column(i).vertices.size();
                uint p = N;
                for (uint a = adjacent; a; a &= a - 1) {
                    uint j = std::countr_zero(a);
                    if (p == N || width(j, i) < visits) {
                        visits = width(j, i);
                        p = j;
                    }
                }
                visits = visits * 32 / (1 + std::popcount(adjacent));
                if (visits < cost) {
                    cost = visits;
                    best = i;
                    prev = p;
                }
            }
            if (best == N)
                return false;
            order[count++] = best;
            parents[best] = prev;
            for (uint a = tree.adjacent[best] & done; a; a &= a - 1) {
                uint j = std::countr_zero(a);
                if (width(best, j) <= width(j, best))
                    edges.push_back({best, j, tree.edge(best, j)});
                else
                    edges.push_back({j, best, tree.edge(j, best)});
            }
            done |= 1u << best;
        }


        auto traverse = [&](auto &&self, uint depth, uint bound) -> bool {
            if (depth == count) {
                if (tuples.size() >= maxTuples)
                    return false;
                tuples.push_back(path);
                return true;
            }
            const uint i = order[depth], p = parents[i], roles = tree.nodes[i].roles;
            auto visit = [&](uint x) {
                if (!budget)
                    return false;
                --budget;
                if ((rows.masks[x] & roles) != roles)
                    return true;
                path[i] = x;
                for (uint m = bound & tree.adjacent[i] & ~(1u << p); m; m &= m - 1) {
                    const uint j = std::countr_zero(m);
                    uint a = i, b = j;
                    if (width(a, b) > width(b, a))
                        std::swap(a, b);
                    if (!present(rows, delta, delta.scratch.get(), path[a], path[b], tree.edge(a, b), &budget))
                        return budget != 0;
                }
                return self(self, depth + 1, bound | (1u << i));
            };
            if (p == N) {
                for (uint x : column(i).vertices)
                    if (!visit(x))
                        return false;
            } else {
                const uint slot = tree.edge(p, i);
                for (uint x : rows.neighbors(path[p], slot))
                    if (!visit(x))
                        return false;
                for (uint h = delta.scratch[path[p]]; h != Delta::none; h = delta.links[h].next) {
                    if (!budget)
                        return false;
                    --budget;
                    if (delta.links[h].edge == rows.runs->edge[slot] && !visit(delta.links[h].to))
                        return false;
                }
            }
            return true;
        };
        if (!traverse(traverse, 0, 0))
            return false;
        if (tuples.empty())
            return true;
        for (uint m = tree.core; m; m &= m - 1) {
            const uint i = std::countr_zero(m);
            bool needed = tree.changing(i);
            for (auto e : edges)
                needed |= e.left == i && (rows.runs->changing & (1u << e.slot));
            if (!needed)
                continue;
            first[i].assign(column(i).vertices.size(), none);
            next[i].resize(tuples.size());
            for (uint id = 0; id < tuples.size(); ++id) {
                auto &head = first[i][column(i).id[tuples[id][i]]];
                next[i][id] = head;
                head = id;
            }
        }
        return true;
    }

    static bool present(const Rows &rows, const Delta &delta, const uint *heads,
                        uint x, uint y, uint slot, size_t *budget = nullptr) {
        const auto base = rows.neighbors(x, slot);
        if (std::binary_search(base.begin(), base.end(), y))
            return true;
        for (uint p = heads[x]; p != Delta::none; p = delta.links[p].next) {
            if (budget) {
                if (!*budget)
                    return false;
                --*budget;
            }
            if (delta.links[p].to == y && delta.links[p].edge == rows.runs->edge[slot])
                return true;
        }
        return false;
    }
};

} // namespace paracosm::safe_update
