#pragma once

#include "delta.hpp"
#include <array>
#include <bit>
#include <atomic>

namespace paracosm::safe_update {

// A bounded alternative to the two-path join for chorded and longer
// cycles. Enumerate *possible* tuples on the union graph. A tuple has no
// weight until every core constraint is satisfied in the worker's prefix.
template<uint N>
struct SparseCore {
    using Tuple = std::array<uint, N>;
    static constexpr size_t maxTuples = 1u << 21;
    // Charge tiles in blocks to avoid per-candidate synchronization.
    // At most one partial block per tile is outstanding. Check exact
    // totals again after all tiles have joined.
    struct Meter {
        std::atomic<size_t> &total;
        size_t limit, local = 0;
        bool take() {
            constexpr size_t block = 4096;
            if (++local < block)
                return true;
            local = 0;
            return total.fetch_add(block, std::memory_order_relaxed) + block <= limit;
        }
        void flush() const { total.fetch_add(local, std::memory_order_relaxed); }
    };

    static constexpr uint none = UINT32_MAX;
    struct Edge {
        uint left, right, slot;
    };
    std::vector<Tuple> tuples;
    std::vector<Edge> edges;
    std::array<std::vector<uint>, N> first, next;

    template<class Tree, class Columns, class View>
    bool build(const Tree &tree, const Columns &columns, const View &rows, const Delta &delta,
               size_t budget, size_t capacity) {
        auto column = [&](uint i) -> const auto & { return columns[tree.nodes[i].column]; };
        auto width = [&](uint i, uint j) { return column(i).maximum[tree.edge(i, j)]; };
        Tuple order{}, parents{};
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

        // Interleave roots to spread skew. The caller supplies one team
        // shared with the other core builds. Each tile owns its path and
        // output until the taskgroup completes.
        // A rare first role can have just a handful of hub vertices.
        // Stripe the second expansion in that case, across the same
        // team and budget as the rest of the enumeration.
        const bool hubs = column(order[0]).vertices.size() < 128 && count > 1;
        const size_t tiles = 64;
        std::vector<std::vector<Tuple>> parts(tiles);
        std::atomic<size_t> charged{0}, produced{0};
        std::atomic<bool> exceeded{false};
        auto enumerate = [&](size_t tile) {
            Tuple path{};
            auto &output = parts[tile];
            Meter visits{charged, budget}, space{produced, capacity};
            auto traverse = [&](auto &&self, uint depth, uint bound) -> bool {
                if (depth == count) {
                    if (!space.take())
                        return false;
                    output.push_back(path);
                    return true;
                }
                const uint i = order[depth], p = parents[i], roles = tree.nodes[i].roles;
                auto visit = [&](uint x) {
                    if (!visits.take())
                        return false;
                    if ((rows.masks[x] & roles) != roles)
                        return true;
                    path[i] = x;
                    for (uint m = bound & tree.adjacent[i] & ~(1u << p); m; m &= m - 1) {
                        const uint j = std::countr_zero(m);
                        uint a = i, b = j;
                        if (width(a, b) > width(b, a))
                            std::swap(a, b);
                        if (!present(rows, delta, delta.scratch[path[a]], path[a], path[b], tree.edge(a, b), &visits))
                            return !exceeded.load(std::memory_order_relaxed) && charged.load(std::memory_order_relaxed) <= budget;
                    }
                    return self(self, depth + 1, bound | (1u << i));
                };
                if (p == N) {
                    const auto &roots = column(i).vertices;
                    for (size_t j = hubs ? 0 : tile; j < roots.size(); j += hubs ? 1 : tiles)
                        if (exceeded.load(std::memory_order_relaxed) || !visit(roots[j]))
                            return false;
                } else {
                    const uint slot = tree.edge(p, i);
                    auto row = rows.neighbors(path[p], slot);
                    const bool stripe = hubs && depth == 1;
                    for (size_t j = stripe ? tile : 0; j < row.size(); j += stripe ? tiles : 1)
                        if (!visit(row[j]))
                            return false;
                    if (!(rows.runs->changing & (1u << slot)))
                        return true;
                    for (uint h = delta.scratch[path[p]]; h != Delta::none; h = delta.links[h].next) {
                        if (!visits.take())
                            return false;
                        if (stripe && delta.links[h].to % tiles != tile)
                            continue;
                        if (delta.links[h].edge == rows.runs->edge[slot] && !visit(delta.links[h].to))
                            return false;
                    }
                }
                return true;
            };
            if (!traverse(traverse, 0, 0))
                exceeded.store(true, std::memory_order_relaxed);
            visits.flush();
            space.flush();
        };
#pragma omp taskloop shared(enumerate) grainsize(1)
        for (size_t tile = 0; tile < tiles; ++tile)
            enumerate(tile);
        if (exceeded || produced > capacity || charged > budget)
            return false;
        tuples.reserve(produced);
        for (auto &part : parts) {
            tuples.insert(tuples.end(), part.begin(), part.end());
            std::vector<Tuple>().swap(part);
        }
        // Static constraints have already been proved by enumeration.
        // Only mutable edges need pending counters at prefix restore.
        std::erase_if(edges, [&](Edge e) { return !(rows.runs->changing & (1u << e.slot)); });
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

    template<class View>
    static bool present(const View &rows, const Delta &delta, uint firstLink,
                        uint x, uint y, uint slot, Meter *meter = nullptr) {
        const auto base = rows.neighbors(x, slot);
        if (std::binary_search(base.begin(), base.end(), y))
            return true;
        if (!(rows.runs->changing & (1u << slot)))
            return false;
        for (uint p = firstLink; p != Delta::none; p = delta.links[p].next) {
            if (meter && !meter->take())
                return false;
            if (delta.links[p].to == y && delta.links[p].edge == rows.runs->edge[slot])
                return true;
        }
        return false;
    }
};

} // namespace paracosm::safe_update
