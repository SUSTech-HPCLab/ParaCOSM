#pragma once

#include "delta.hpp"

namespace paracosm::safe_update {

// NewSP's neighborhood cover grouped by (neighbor label, edge label).
// The final graph of an insertion-only stream is a necessary-condition
// filter for every prefix. Never use its witnesses as positive edge tests.
class Neighborhood {
    struct Group {
        uint label, edge, slot, roles;
    };
    std::array<std::vector<Group>, 32> groups;
    std::array<uint, 256> byLabel{};
    const Graph& query;
    uint needs[32]{}, high = 0, leaves = 0;

    template<class Accept>
    static bool scan(const Rows& rows, const Delta& delta, uint v, const Group& g, Accept accept) {
        if (rows.runs) {
            for (uint w : rows.neighbors(v, g.slot))
                if (accept(w)) return true;
        } else {
            for (const uint& w : rows.range(v, g.label))
                if (rows.labels[w] == g.label && rows.edgeLabel(&w) == g.edge && accept(w))
                    return true;
        }
        for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
            const auto& link = delta.links[p];
            if (link.edge == g.edge && rows.labels[link.to] == g.label && accept(link.to))
                return true;
        }
        return false;
    }

    // A fresh data neighbor may displace an earlier witness. Store just the
    // role masks of matched witnesses. At most 31 fit, even at a high-degree hub.
    struct Matching {
        uint occupied = 0;
        std::array<uint, 32> witness;
        bool augment(uint choices, uint& seen) {
            const uint free = choices & ~occupied;
            if (free) {
                uint bit = free & -free;
                occupied |= bit;
                witness[std::countr_zero(bit)] = choices;
                return true;
            }
            while (uint remaining = choices & ~seen) {
                const uint i = std::countr_zero(remaining);
                seen |= 1u << i;
                if (augment(witness[i], seen)) {
                    witness[i] = choices;
                    return true;
                }
            }
            return false;
        }
    };

    static bool local(const Rows& rows, const Delta& delta, uint v, const Group& g, const uint* cover) {
        if (std::has_single_bit(g.roles))
            return scan(rows, delta, v, g, [&](uint w) { return cover[w] & g.roles; });
        Matching matches;
        return scan(rows, delta, v, g, [&](uint w) {
            uint seen = 0;
            matches.augment(cover[w] & g.roles, seen);
            return matches.occupied == g.roles;
        });
    }

    static bool enough(const Rows& rows, const Delta& delta, uint v, const Group& g, bool fast) {
        size_t need = std::popcount(g.roles);
        if (fast && (rows.runs || (rows.grouped() && !rows.edge_labels && !g.edge))) {
            const size_t have = rows.runs ? rows.neighbors(v, g.slot).size() : rows.range(v, g.label).size();
            if (have >= need) return true;
            need -= have;
            for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                const auto& link = delta.links[p];
                if (link.edge == g.edge && rows.labels[link.to] == g.label && !--need)
                    return true;
            }
            return false;
        }
        return scan(rows, delta, v, g, [&](uint) { return !--need; });
    }

public:
    Neighborhood(const Graph& q, const Rows& rows) : query(q) {
        for (uint u = 0; u < q.NumVertices(); ++u) {
            const uint label = q.GetVertexLabel(u);
            if (label < byLabel.size()) byLabel[label] |= 1u << u;
            auto& list = groups[u];
            const auto& ns = q.GetNeighbors(u);
            if (ns.size() == 1)
                leaves |= 1u << u;
            for (size_t i = 0; i < ns.size(); ++i) {
                const uint l = q.GetVertexLabel(ns[i]), e = q.GetNeighborLabels(u)[i];
                if (l < 16) {
                    const uint bit = 1u << l;
                    if (needs[u] & (bit << 16))
                        high |= 1u << u;
                    needs[u] |= bit | ((needs[u] & bit) << 16);
                }
                auto it = std::find_if(list.begin(), list.end(),
                    [&](const Group& g) { return g.label == l && g.edge == e; });
                if (it == list.end())
                    list.push_back({l, e, rows.runs ? rows.runs->code(label, l, e) : 0, 1u << ns[i]});
                else
                    it->roles |= 1u << ns[i];
            }
        }
    }

    std::unique_ptr<uint[]> build(const Rows& rows, const Delta& delta, size_t threads,
                                  bool injective, bool fast) const {
        const auto n = rows.vertices;
        // Dense grouped plans already have base frequency masks. Merge
        // the stream once per row and probe groups only above two hits.
        const bool summarized = fast && rows.masks && rows.grouped() && !rows.runs && !rows.edge_labels;
        const auto& masks = rows.masks;
        std::unique_ptr<uint[]> cover(new uint[n]), result(injective ? new uint[n] : nullptr);
#pragma omp parallel for num_threads(threads) schedule(static, 4096)
        for (size_t v = 0; v < n; ++v) {
            const uint l = rows.labels[v];
            uint possible = 0;
            if (l < byLabel.size()) possible = byLabel[l];
            else
                for (uint u = 0; u < query.NumVertices(); ++u)
                    if (query.GetVertexLabel(u) == l) possible |= 1u << u;
            if (summarized && possible) {
                uint have = masks[v];
                for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                    uint bit = 1u << delta.links[p].label;
                    have |= bit | ((have & bit) << 16);
                }
                for (uint m = possible; m; m &= m - 1) {
                    const uint u = std::countr_zero(m);
                    if ((have & needs[u]) != needs[u])
                        possible &= ~(1u << u);
                }
            }
            for (uint m = summarized ? possible & high : possible; m; m &= m - 1) {
                const uint u = std::countr_zero(m);
                for (const auto& g : groups[u])
                    if (!enough(rows, delta, v, g, fast)) {
                        possible &= ~(1u << u);
                        break;
                    }
            }
            cover[v] = possible;
        }
        if (!injective) return cover;
        // In a simple graph each data neighbor belongs to just one group.
        // CaLiG local injectivity therefore decomposes into independent matches.
#pragma omp parallel for num_threads(threads) schedule(static, 1024)
        for (size_t v = 0; v < n; ++v) {
            uint possible = cover[v];
            for (uint m = possible; m; m &= m - 1) {
                const uint u = std::countr_zero(m);
                for (const auto& g : groups[u])
                    if ((g.roles & ~leaves) && !local(rows, delta, v, g, cover.get())) {
                        possible &= ~(1u << u);
                        break;
                    }
            }
            result[v] = possible;
        }
        return result;
    }
};

} // namespace paracosm::safe_update
