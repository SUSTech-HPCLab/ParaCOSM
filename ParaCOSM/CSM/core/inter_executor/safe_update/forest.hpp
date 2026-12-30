#pragma once

#include "plan.hpp"

namespace paracosm::safe_update {

// A connected tree order has one earlier neighbour per unbound role.
// Removing the bound roles can split the rest into independent factors.
// Connect equal-label roles as well: injectivity can couple two branches
// even when no query edge connects them.
struct Forest {
    static constexpr uint none = ~0u;
    struct Node {
        uint parent, edge, label, slot;
        uint conflicts, dependencies, children, reserved;
        uint role, arm = none;
    };
    std::array<Node, 32> nodes{};
    uint roots = 0;

    Forest(const Graph &q, const Rows &rows, const std::vector<uint> &order) {
        std::array<uint, 32> adjacent{};
        for (uint i = 0; i < order.size(); ++i) {
            const uint u = order[i];
            auto &n = nodes[i];
            n.role = 1u << u;
            n.label = q.GetVertexLabel(u);
            const auto &ns = q.GetNeighbors(u);
            for (uint j = 0; j < i; ++j) {
                const auto it = std::find(ns.begin(), ns.end(), order[j]);
                if (it != ns.end()) {
                    n.parent = j;
                    n.edge = q.GetNeighborLabels(u)[it - ns.begin()];
                    n.slot = rows.runs ? rows.runs->code(nodes[j].label, n.label, n.edge) : n.label;
                    adjacent[i] |= 1u << j;
                    adjacent[j] |= 1u << i;
                }
            }
        }
        // A pendant role can be counted from its parent degree when
        // every potential collision is also adjacent to that parent.
        // Each non-leaf sibling is then guaranteed to consume one slot
        // in any completion. Reserve slots for earlier pendant siblings
        // only, and never subtract the still invisible anchor edge.
        uint free = 0;
        for (uint i = 2; i < order.size(); ++i) {
            auto &n = nodes[i];
            if (q.GetDegree(order[i]) != 1)
                continue;
            bool local = true;
            for (uint j = 0; j < order.size(); ++j) {
                if (i == j || nodes[j].label != n.label || j == n.parent)
                    continue;
                if (!(adjacent[n.parent] & (1u << j))) {
                    local = false;
                    break;
                }
                if ((n.parent < 2 && j < 2) || (j > i && q.GetDegree(order[j]) == 1))
                    continue;
                const auto edge = j > n.parent ? nodes[j].edge : nodes[n.parent].edge;
                n.reserved += edge == n.edge;
            }
            if (local)
                free |= 1u << i;
            else
                n.reserved = 0;
        }
        for (uint i = 2; i < order.size(); ++i)
            for (uint j = 0; j < i; ++j)
                if (nodes[j].label == nodes[i].label && nodes[i].parent != j &&
                    !(free & ((1u << i) | (1u << j)))) {
                    nodes[i].conflicts |= 1u << j;
                    adjacent[i] |= 1u << j;
                    adjacent[j] |= 1u << i;
                }
        // Each component uses its first role as the next binding.
        // The union of its edges back to the prefix is a complete
        // memo key. Anchors 0 and 1 are fixed for the entire evaluation.
        auto split = [&](auto &&self, uint pending) -> uint {
            uint roots = 0;
            while (pending) {
                const uint first = std::countr_zero(pending);
                uint component = 0, fringe = 1u << first, neighbors = 0;
                while (fringe) {
                    const uint i = std::countr_zero(fringe);
                    component |= 1u << i;
                    neighbors |= adjacent[i];
                    fringe = neighbors & pending & ~component;
                }
                auto &n = nodes[first];
                n.dependencies = neighbors & ~component & ~3u;
                n.children = self(self, component & ~(1u << first));
                roots |= 1u << first;
                pending &= ~component;
            }
            return roots;
        };
        roots = split(split, ((uint64_t{1} << order.size()) - 1) & ~3u);
    }
};

} // namespace paracosm::safe_update
