#pragma once

#include "delta.hpp"
#include <iostream>

namespace paracosm::safe_update {

// One writer owns both vectors of a row. Publish scalar metadata only after the team joins.
using PendingEdges = std::vector<std::pair<uint, uint>>;

inline void mergeRow(std::vector<uint> &ns, std::vector<uint> &ls, bool labelled,
                     const Delta::Link *links, uint p, PendingEdges &pending) {
    // Shift a small sorted row directly. With a single zero
    // edge label the parallel label row only needs an append.
    if (!labelled) {
        while (p != Delta::none && ns.size() < 32) {
            const auto &x = links[p];
            p = x.next;
            size_t n = ns.size();
            ns.push_back(x.to);
            while (n && ns[n - 1] > x.to) {
                ns[n] = ns[n - 1];
                --n;
            }
            ns[n] = x.to;
            ls.push_back(0);
        }
        if (p == Delta::none)
            return;
    }
    // Unique neighbours make the final sorted row independent
    // of insertion order. Use direct inserts for short lists.
    for (unsigned n = 0; n < 8 && p != Delta::none; ++n) {
        const auto &x = links[p];
        p = x.next;
        auto it = std::lower_bound(ns.begin(), ns.end(), x.to);
        const auto pos = it - ns.begin();
        ns.insert(it, x.to);
        if (labelled)
            ls.insert(ls.begin() + pos, x.edge);
        else
            ls.push_back(0);
    }
    if (p == Delta::none)
        return;
    // Merge the remainder backwards into reserved capacity so
    // a high fan-in row does not shift its full tail per edge.
    pending.clear();
    for (; p != Delta::none; p = links[p].next)
        pending.emplace_back(links[p].to, links[p].edge);
    std::sort(pending.begin(), pending.end());
    size_t old = ns.size(), out = old + pending.size();
    ns.resize(out);
    ls.resize(out);
    while (!pending.empty()) {
        --out;
        if (old && ns[old - 1] > pending.back().first) {
            --old;
            ns[out] = ns[old];
            ls[out] = ls[old];
        } else {
            ns[out] = pending.back().first;
            ls[out] = pending.back().second;
            pending.pop_back();
        }
    }
}

struct RowWriter {
    std::vector<std::vector<uint>> &neighbors, &labels;
    const Rows &rows;
    const Delta &delta;
    alignas(64) std::atomic<size_t> nextBlock{0};

    bool started() const { return nextBlock.load(std::memory_order_relaxed) != 0; }
    bool drained() const { return nextBlock.load(std::memory_order_relaxed) >= rows.blocks.size(); }

    bool commit() {
        bool wrote = false;
        PendingEdges pending;
        for (;;) {
            const size_t k = nextBlock.fetch_add(1, std::memory_order_relaxed);
            if (k >= rows.blocks.size())
                break;
            const size_t end = std::min(rows.vertices, (k + 1) * Rows::span);
            for (size_t v = k * Rows::span; v < end; ++v) {
#if defined(__GNUC__) || defined(__clang__)
                if (v + 32 < end && delta.scratch[v + 32] != Delta::none) {
                    __builtin_prefetch(&delta.links[delta.scratch[v + 32]]);
                    __builtin_prefetch(neighbors[v + 32].data(), 1);
                    __builtin_prefetch(labels[v + 32].data(), 1);
                }
#endif
                uint p = delta.scratch[v];
                if (p == Delta::none)
                    continue;
                wrote = true;
                mergeRow(neighbors[v], labels[v], bool(rows.edge_labels), delta.links.get(), p, pending);
            }
        }
        return wrote;
    }
};

inline void verifyGraph(const Graph &graph, const Rows &rows, const Delta &delta) {
    size_t arcs = 0;
    for (size_t v = 0; v < rows.vertices; ++v) {
        auto off = rows.offsets.get() + v * rows.stride;
        auto &ns = graph.GetNeighbors(v);
        auto &ls = graph.GetNeighborLabels(v);
        auto contains = [&](uint u, uint l) {
            auto it = std::lower_bound(ns.begin(), ns.end(), u);
            if (it == ns.end() || *it != u || ls[it - ns.begin()] != l ||
                !graph.HasNeighborWithLabel(v, u, l))
                throw std::logic_error("committed edge or edge label mismatch");
        };
        if (ns.size() != ls.size() || !std::is_sorted(ns.begin(), ns.end()))
            throw std::logic_error("committed row is not sorted");
        size_t degree = off[rows.stride - 1] - off[0];
        for (size_t p = off[0]; p < off[rows.stride - 1]; ++p)
            contains(rows.targets[p], rows.edge_labels ? rows.edge_labels[p] : 0);
        for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
            contains(delta.links[p].to, delta.links[p].edge);
            ++degree;
        }
        if (degree != ns.size())
            throw std::logic_error("committed degree mismatch");
        arcs += degree;
    }
    if (arcs != size_t(graph.NumEdges()) * 2)
        throw std::logic_error("committed edge count mismatch");
    std::cout << "Verified graph edges=" << arcs / 2 << '\n';
}

} // namespace paracosm::safe_update
