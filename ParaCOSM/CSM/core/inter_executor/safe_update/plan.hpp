#pragma once

#include "rows.hpp"

namespace paracosm::safe_update {

// Compile query constraints once, before search workers start.
using Orders = std::vector<std::vector<uint>>;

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
    uint8_t summary = 0;
};
using Plan = std::vector<Step>;
using Path = std::array<uint,32>;

inline std::vector<Plan> makePlans(const Graph &query, const Orders &orders) {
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

struct Directions {
    std::array<uint, 8> fwd{}, rev{};
};
inline std::vector<Directions> cyclePaths(const Graph &q, const Rows &rows,
                                   const Orders &orders) {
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

// A leaf can be counted once its parent and the other occurrences
// of its label are bound. Pair two leaves of the same label so that
// they can be counted together, subtracting shared candidates once.
// This transformation only applies to the grouped, single-edge-label DFS.
inline void orderLeaves(Plan &plan, const Graph &q, const std::vector<uint> &order) {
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
inline void prepareSuffixes(Plan &plan, bool noMasks, bool packThree) {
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
inline void closeComponents(const Graph &q, std::vector<uint> &order) {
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

// Minimize the estimated number of distinct suffix keys over connected
// orders. Two variables remain dependent if a query edge or a possible
// injectivity conflict crosses the cut. A factored pendant group adds a
// clique on its parents and the core vertices excluded by its label.
inline void orderByWidth(const Graph &q, std::vector<uint> &order, uint keyLimit) {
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

// The remaining vertices must form one degree-two path. Its endpoints
// can touch the same prefix vertex (a ring through an articulation).
// Use the final search order if leaves have been reordered.
struct Tail {
    size_t start = 0;
    uint left = 0, right = 0;
    Directions labels;
};
inline Tail findTail(const Graph &q, const std::vector<uint> &order, size_t labelCount) {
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

} // namespace paracosm::safe_update
