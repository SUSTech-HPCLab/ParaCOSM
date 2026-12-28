#pragma once

#include "replay.hpp"

namespace paracosm::safe_update {

// Build partition boundaries while disjoint workers reserve physical rows.
template<class Reserve, class Prefetch>
inline void initializeRows(Rows &rows, Delta &delta, const EdgeRuns &types, const Support &support,
                           LeafIndex &index, const Domains &domains, const ReplayLayout &layout,
                           size_t threads, Reserve reserve, Prefetch prefetch) {
    const auto &vertex_labels = rows.data.vlabels_;
    const auto band = layout.band;
    const auto headCount = layout.headCount;
    auto reserveBlock = [&](size_t k) {
        const size_t end = std::min(rows.vertices, (k + 1) * Rows::span);
        for (size_t v = k * Rows::span; v < end; ++v) {
#if defined(__GNUC__) || defined(__clang__)
            if (v + 32 < end && delta.scratch[v + 32] != Delta::none) {
                __builtin_prefetch(&delta.links[delta.scratch[v + 32]]);
                prefetch(v + 32);
            }
#endif
            if (support.roles)
                support.finish(v, rows, delta);
            size_t extra = 0;
            for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                if (rows.runs) {
                    const auto &link = delta.links[p];
                    const auto bit = 1u << (types.code(vertex_labels[v], link.label, link.edge) - 1);
                    auto &mask = rows.masks[v];
                    mask |= bit | ((mask & bit) << 16);
                }
                ++extra;
            }
            if (!extra)
                continue;
            if (delta.runs)
                delta.indexRuns(delta.scratch[v]);
            reserve(v, extra);
        }
    };
    const bool replicate = index.copies.size() > 1;
    // On wide teams, overlap adjacency reservations with seed construction.
    // The other workers only touch immutable links and shared seed tables.
#pragma omp parallel num_threads(threads)
    {
        const size_t tid = omp_get_thread_num();
        const size_t team = omp_get_num_threads();
        const size_t writers = delta.seeds.empty() || team < 24 ? team : team / 2;
        // Fault in each large page once before different workers
        // populate the rows that fall within the same page.
        if (layout.preTouch) {
#pragma omp for schedule(static, 1)
            for (size_t j = 0; j < headCount * delta.seeds.size(); j += ReplayLayout::huge)
                delta.snapshots[j] = 0;
        }
        if (replicate && team == delta.nodes.size())
            index.populate(rows, domains, delta.nodes, tid);
        else if (!tid && replicate)
            index.copies.clear(); // never publish a partial replica
        if (tid < writers) {
            for (size_t k = tid; k < rows.blocks.size(); k += writers) {
                if (team == writers)
                    for (size_t v = k * Rows::span; v < std::min(rows.vertices, (k + 1) * Rows::span); ++v)
                        delta.seedRow(v, band);
                reserveBlock(k);
            }
        } else {
            const size_t n = team - writers;
            for (size_t v = rows.vertices * (tid - writers) / n;
                 v < rows.vertices * (tid - writers + 1) / n; ++v)
                delta.seedRow(v, band);
        }
    }
    rows.summary = nullptr;
}

} // namespace paracosm::safe_update
