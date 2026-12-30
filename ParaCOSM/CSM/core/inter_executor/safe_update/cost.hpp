#pragma once

#include "intersections.hpp"

namespace paracosm::safe_update {

// Work is expressed in equivalent candidate visits, not elapsed time.
// A planning sample is read only. No sampled match is credited to an
// update, and no estimate can be used as a test of edge visibility.
struct SearchCost {
    uint64_t visits = 0, build = 0, avoid = 0, peak = 0;
    size_t mean = 0, handoff = 0;
    bool columns = false, priority = false, dense = false;

    SearchCost() = default;
    SearchCost(const Graph &q, const Rows &rows, const Delta &delta, const std::vector<Plan> &plans,
               size_t updates, size_t team, bool factored, bool skew) {
        if (!updates)
            return;
        const ReadRows view(rows);
        const bool typed = rows.runs && rows.runs->vl == 1;
        const uint roles = q.NumVertices();
        const size_t stride = (updates + 511) / 512;
        size_t samples = 0;
        // Inspect the first two expansion levels after a matching anchor.
        // The first level's width is the narrowest eligible row. Sample
        // one child from that row to estimate the second level. A missing
        // base edge may arrive later, so these are only cost estimates.
        for (size_t j = 0; j < updates; j += stride) {
            const auto *link = delta.links.get() + 2 * j;
            uint64_t work = 0;
            for (const auto &plan : plans) {
                for (uint flip = 0; flip != 2; ++flip) {
                    uint path[3] = {link[flip].to, link[flip ^ 1].to, 0};
                    if (rows.labels[path[0]] != plan[0].label || rows.labels[path[1]] != plan[1].label ||
                        plan[1].back.empty() || plan[1].back.front().edge != link->edge)
                        continue;
                    uint64_t paths = 1;
                    for (size_t d = 2; d < std::min<size_t>(4, roles); ++d) {
                        const auto &step = plan[d];
                        std::span<const uint> list;
                        bool first = true;
                        for (auto b : step.back) {
                            auto row = view.candidates(path[b.parent], step.label, b.edge);
                            if (first || row.size() < list.size())
                                list = row;
                            first = false;
                        }
                        const size_t width = std::min<size_t>(list.size(), 1u << 18);
                        work += paths * (1 + width);
                        if (list.empty() || d == 3)
                            break;
                        path[2] = list[(samples * 131 + flip) % list.size()];
                        paths = width;
                    }
                }
            }
            visits += work;
            peak = std::max(peak, work);
            ++samples;
        }
        mean = std::max<uint64_t>(1, visits / samples);
        // Saturate the extrapolation on large graphs.
        visits = std::min<uint64_t>(mean, 1u << 29) * updates;
        const size_t remaining = std::max<size_t>(roles, 4) - 3;
        // Two packed sweeps, adjusting for cheaper sequential access.
        // Single-label typed joins already perform full domain refinement,
        // so the second filter can only save redundant propagation.
        build = uint64_t(rows.vertices) * roles / 4;
        avoid = typed ? 0 : visits / 4 * std::min<size_t>(remaining, 8);
        // On sparse plans, missing a support near the end can
        // invalidate an entire Cartesian product. Extrapolate across
        // unclosed roles with the observed tail-to-mean ratio.
        if (!rows.runs && q.NumEdges() <= roles && !factored) {
            const auto tail = std::clamp<uint64_t>(peak / mean, 1, 8);
            avoid = std::min(avoid, UINT64_MAX / tail) * tail;
        }
        columns = !factored && avoid > build;
        dense = !factored && rows.grouped() && !rows.edge_labels && roles <= 10 && roles >= 6 &&
                q.NumEdges() * 2 >= roles * 3 && peak >= 128;
        for (const auto &plan : plans)
            for (const auto &step : plan) {
                if (step.label >= rows.stride - 1)
                    dense = false;
                for (auto b : step.back)
                    if (b.edge != 0)
                        dense = false;
            }
        // Reordering a band trades extra linked-list traversal for a
        // shorter critical path. Keep almost uniform claims in order.
        priority = skew && !factored && peak > 12 * mean && visits > 4 * updates;
        handoff = std::clamp<size_t>(mean * std::min<size_t>(team, 32), 4096, 65536);
    }

    // A hub reached only late in the plan can escape both sampled
    // levels. Its filtered separator domain bounds the fanout to inspect.
    void refine(const Rows &rows, const Delta &delta, const Intersections &index, size_t n, size_t threads) {
        if (!index.small || n < 8192)
            return;
        // A large upper bound on row visits means little if no changed
        // edge can bind either endpoint after domain refinement.
        size_t possible = 0;
#pragma omp parallel for num_threads(threads) schedule(static) reduction(+ : possible)
        for (size_t j = 0; j < n; ++j) {
            const auto *p = delta.links.get() + 2 * j;
            possible += rows.masks[p[0].to] && rows.masks[p[1].to];
        }
        if (!possible) {
            visits = 0;
            return;
        }
        for (uint m = index.small & rows.runs->internal; m; m &= m - 1) {
            uint r = std::countr_zero(m);
            const auto &role = rows.runs->roles[r];
            for (uint x : index.domains[r])
                for (uint a = role.adjacent; a; a &= a - 1) {
                    auto width = rows.neighbors(x, role.slot[std::countr_zero(a)]).size();
                    visits = std::max<uint64_t>(visits, width * n / index.domains[r].size());
                }
        }
    }

    // Once a worker has reached an expensive subtree, use the measured
    // work per sibling in place of the plan-wide prior. Extra idle peers
    // amortize a single notification. Only donate profitable suffixes.
    size_t batch(size_t perSibling, size_t left, size_t idle, unsigned depth) const {
        const auto helpers = std::min<size_t>({idle, left, 8});
        if (!helpers || !perSibling)
            return 0;
        const size_t overhead = std::max<size_t>(1024, handoff / (depth ? 4 : 1));
        const size_t cutoff = overhead + overhead / helpers;
        if (perSibling <= (cutoff - 1) / left)
            return 0;
        const size_t share = std::max<size_t>(1, left / (4 * (1 + helpers)));
        return std::clamp<size_t>((overhead / 4) / perSibling, 1, std::min<size_t>(share, 16));
    }
};

} // namespace paracosm::safe_update
