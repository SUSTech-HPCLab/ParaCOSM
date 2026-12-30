#pragma once

#include "domains.hpp"
#include <unordered_set>

namespace paracosm::safe_update {

// Per-stream insertion lists, partition snapshots and optional read-only indices.
// Two directed list nodes per accepted edge, built once for the whole team.
// Only following a head published to this worker makes a node reachable.
struct Delta {
    static constexpr uint none = std::numeric_limits<uint>::max();
    struct Link {
        uint to, edge, next, label;
    };
    std::unique_ptr<Link[]> links;
    // Contiguous same-edge runs in an incoming list. Each skip points
    // to the first *older* link outside that run. No visibility test.
    struct Run { uint next, count; };
    std::unique_ptr<Run[]> runs;
    void indexRuns(uint p) {
        while (p != none) {
            uint first = p, count = 0;
            do {
                p = links[p].next;
                ++count;
            } while (p != none && links[p].edge == links[first].edge);
            for (uint j = first; j != p; j = links[j].next)
                runs[j] = {p, count--};
        }
    }
    std::unique_ptr<uint[]> scratch;
    // Keep all immutable boundary snapshots in a single contiguous arena.
    std::unique_ptr<uint[]> snapshots;
    std::vector<uint *> seeds;
    // On sparse streams, each touched vertex already owns a unique
    // terminal link in scratch. Use its index plus one as the row slot.
    // Untouched vertices share slot zero (none + 1 wraps to zero).
    // The slot identifies a vertex only. Visibility still follows the
    // private list head advanced in exact stream order.
    bool sparse = false;
    // Links are stored in pairs, in stream order. Walk each row backwards
    // during initialization only, recording the incoming list head
    // at each partition boundary. Searches only follow published heads.
    void seedRow(uint v, size_t band) {
        auto p = scratch[v];
        if (sparse) {
            if (p == none)
                return;
            v = p + 1;
        }
        for (size_t k = seeds.size(); k; --k) {
            while (p != none && p >= 2 * k * band)
                p = links[p].next;
            seeds[k - 1][v] = p;
        }
    }
    Delta(size_t vertices, size_t n) : links(new Link[2 * n]), scratch(new uint[vertices]) {}

    std::vector<unsigned> nodes;
    template<class Index>
    void build(const std::vector<InsertUnit> &stream, std::span<const uint> labels, size_t threads,
               std::vector<uint> &selected, Rows &rows, const std::vector<std::vector<uint>> &adj, Index &index) {
        // A small subset of workers scans the filtered edges in input order.
        // Each owns disjoint blocks of rows. Test duplicates at the smaller
        // endpoint so opposite directions always use the same row.
        // The remaining workers pack the initial adjacency concurrently.
        bool compact = false;
        nodes.resize(threads);
        size_t active = 0;
#pragma omp parallel num_threads(threads) reduction(|| : compact)
        {
            const size_t tid = omp_get_thread_num();
            nodes[tid] = currentNode();
            if (!tid)
                active = omp_get_num_threads();
            if (index.requested) {
#pragma omp barrier
#pragma omp single
                { index.allocate(rows, nodes, active); }
            }
            // Stripe whole row blocks to balance hot low-numbered vertices.
            // Each owner scans the same stream, so bound the number of scans.
            const auto owners = std::bit_floor(static_cast<unsigned>(
                std::clamp(omp_get_num_threads() / 4, 1, 4)));
            if (tid < owners) {
                for (size_t k = tid; k < rows.blocks.size(); k += owners)
                    std::fill(scratch.get() + k * Rows::span,
                              scratch.get() + std::min(labels.size(), (k + 1) * Rows::span), none);
                // For long rows, defer the exact check until the owner's
                // list is complete. Check each unordered pair at min(x,y).
                std::vector<uint> hubs;
                // A high-fanout row already scheduled for the exact
                // check need not walk the same 128 predecessors on
                // every insertion. A collision only causes a recheck.
                std::array<uint, 128> deferred;
                deferred.fill(none);
                auto append = [&](uint j, uint x, uint y, uint label) {
                    if (((x / Rows::span) & (owners - 1)) != tid)
                        return;
                    auto &cached = deferred[x % deferred.size()];
                    if (x < y && !compact && cached != x) {
                        uint examined = 0;
                        for (uint p = scratch[x]; p != none; p = links[p].next) {
                            if (links[p].to == y) {
                                compact = true;
                                break;
                            }
                            if (++examined == 128) {
                                hubs.push_back(x);
                                cached = x;
                                break;
                            }
                        }
                    }
                    links[j] = {y, label, scratch[x], labels[y]};
                    scratch[x] = j;
                };
                for (uint j = 0; j < selected.size(); ++j) {
                    const auto &e = stream[selected[j]];
                    append(2 * j, e.id1, e.id2, e.label);
                    append(2 * j + 1, e.id2, e.id1, e.label);
                }
                if (!compact && !hubs.empty()) {
                    std::sort(hubs.begin(), hubs.end());
                    hubs.erase(std::unique(hubs.begin(), hubs.end()), hubs.end());
                    std::vector<uint> neighbors;
                    for (uint x : hubs) {
                        neighbors.clear();
                        for (auto p = scratch[x]; p != none; p = links[p].next)
                            if (x < links[p].to)
                                neighbors.push_back(links[p].to);
                        if (!std::is_sorted(neighbors.rbegin(), neighbors.rend()))
                            std::sort(neighbors.begin(), neighbors.end());
                        if (std::adjacent_find(neighbors.begin(), neighbors.end()) != neighbors.end()) {
                            compact = true;
                            break;
                        }
                    }
                }
            }
#pragma omp for schedule(dynamic, 1)
            for (size_t k = 0; k < rows.blocks.size(); ++k) {
                rows.buildBlock(k, adj);
                index.finishBlock(rows, k, nodes[tid]);
            }
        }
        // Only rebuild if a repeated pair was found. The first occurrence wins in either direction.
        nodes.resize(active);
        if (compact) {
            std::unordered_set<uint64_t> seen;
            seen.reserve(selected.size());
            std::fill_n(scratch.get(), labels.size(), none);
            size_t n = 0;
            for (uint i : selected) {
                const auto &e = stream[i];
                const uint x = e.id1, y = e.id2;
                const auto pair = (uint64_t(std::min(x, y)) << 32) | std::max(x, y);
                if (!seen.insert(pair).second)
                    continue;
                links[2 * n] = {y, e.label, scratch[x], labels[y]};
                links[2 * n + 1] = {x, e.label, scratch[y], labels[x]};
                scratch[x] = 2 * n;
                scratch[y] = 2 * n + 1;
                selected[n++] = i;
            }
            selected.resize(n);
        }
    }
};

// Full-stream support is a necessary condition, never proof of a
// visible edge. Refine role domains by one-hop constraints before
// publishing them. No worker observes a partially refined domain.
inline void refine(Rows &rows, const Delta &delta, EdgeRuns &types, size_t threads, const uint* candidates = nullptr) {
    auto n = rows.vertices;
    auto &roles = types.roles;
    std::unique_ptr<uint[]> next(new uint[n]);
    std::vector<std::array<uint, 32>> conflicts(threads);
#pragma omp parallel num_threads(threads)
    {
#pragma omp for schedule(static)
        for (uint v = 0; v < n; ++v) {
            const auto have = rows.masks[v];
            uint possible = 0;
            if (have)
                for (uint mask = types.all; mask; mask &= mask - 1) {
                    uint i = std::countr_zero(mask);
                    if ((have & roles[i].need) == roles[i].need)
                        possible |= 1u << i;
                }
            rows.masks[v] = candidates ? possible & candidates[v] : possible;
        }
        for (int pass = 0; pass < 2; ++pass) {
#pragma omp for schedule(dynamic, 2048)
            for (uint v = 0; v < n; ++v) {
                auto choices = rows.masks[v];
                if (!choices) {
                    next[v] = 0;
                    continue;
                }
                std::array<uint, 17> supports{};
                for (uint c = 1; c <= types.maxWidth; ++c)
                    for (auto w : rows.neighbors(v, c))
                        supports[c] |= rows.masks[w];
                for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                    const auto &link = delta.links[p];
                    supports[types.code(0, 0, link.edge)] |= rows.masks[link.to];
                }
                for (uint mask = choices; mask; mask &= mask - 1) {
                    uint i = std::countr_zero(mask);
                    for (uint m = roles[i].adjacent; m; m &= m - 1) {
                        const uint j = std::countr_zero(m);
                        if (!(supports[roles[i].slot[j]] & (1u << j))) {
                            choices &= ~(1u << i);
                            break;
                        }
                    }
                }
                next[v] = choices;
                if (pass == 1)
                    for (uint m = choices; m; m &= m - 1)
                        conflicts[omp_get_thread_num()][std::countr_zero(m)] |= choices;
            }
#pragma omp single
            rows.masks.swap(next);
        }
    }
    for (uint m = types.all; m; m &= m - 1) {
        const uint i = std::countr_zero(m);
        if (!std::has_single_bit(roles[i].adjacent))
            continue;
        const uint parent = std::countr_zero(roles[i].adjacent);
        for (uint k = types.all; k; k &= k - 1) {
            const uint j = std::countr_zero(k);
            if (roles[j].adjacent == roles[i].adjacent &&
                roles[j].slot[parent] == roles[i].slot[parent])
                types.siblings[i] |= 1u << j;
        }
    }
    for (auto &part : conflicts)
        for (uint i = 0; i < 32; ++i)
            types.conflict[i] |= part[i];
}

// Estimate reuse from the leaf runs requested across anchor plans. For
// each parent label project at most one run onto a word per vertex and
// node. Never copy the target array or mutable prefix state.
struct LeafIndex {
    std::array<uint, 16> hot{};
    std::vector<std::unique_ptr<uint[]>> copies;
    bool requested = false;
    std::vector<unsigned> ids;
    std::vector<const uint *> sources;

    void prepare(std::vector<Plan> &plans, const Rows &rows) {
        // Bound the optional allocation to 8 MiB per node and 32 MiB total.
        if (!rows.vertices || rows.vertices > (1u << 21))
            return;
        unsigned freq[16][16]{};
        unsigned peak = 0, deep = 0;
        for (const auto &plan : plans) {
            for (size_t j = 2; j < plan.size(); ++j) {
                const auto &x = plan[j];
                if (x.back.size() != 1 || x.label >= rows.stride - 1 || x.paired ||
                    x.same.size() != x.boundNeighbors + 1u ||
                    (!x.factor_at && j + 1 < plan.size()))
                    continue;
                const uint l = plan[x.back.front().parent].label;
                if (l < 16) {
                    // Early leaf factors can be evaluated only a few
                    // times even when present in many anchor plans.
                    deep += (x.factor_at ? x.factor_at : j) >= 6;
                    const auto n = ++freq[l][x.label];
                    if (n > freq[l][hot[l]])
                        hot[l] = x.label;
                    peak = std::max(peak, n);
                }
            }
        }
        // An isolated leaf lookup rarely repays first touch. Require
        // repeated runs, including at least one used in four plans.
        if (peak < 4 || deep < 2)
            return;
        for (auto &plan : plans)
            for (auto &x : plan)
                if (x.back.size() == 1) {
                    const auto l = plan[x.back.front().parent].label;
                    x.localLeaf = l < 16 && x.label == hot[l] && freq[l][hot[l]] >= 2;
                }
        for (uint l = 0; l < hot.size(); ++l)
            if (freq[l][hot[l]] < 2)
                hot[l] = Delta::none;
        requested = true;
    }

    // Run once, after the team has reported its actual NUMA nodes.
    void allocate(const Rows &rows, std::vector<unsigned> nodes, size_t active) {
        nodes.resize(active);
        ids = Domains::uniqueNodes(std::move(nodes));
        if (ids.size() > (1u << 23) / rows.vertices)
            return;
        copies.resize(ids.size());
        sources.resize(rows.blocks.size());
        for (auto &ptr : copies) {
            ptr.reset(new (std::nothrow) uint[rows.vertices]);
            if (!ptr) {
                copies.clear();
                return;
            }
        }
    }

    // Each block has one packing worker. Fill its local replica directly
    // while the packed offsets and targets are hot. No staging allocation.
    void finishBlock(const Rows &rows, size_t k, unsigned node) {
        if (copies.empty())
            return;
        const size_t end = std::min(rows.vertices, (k + 1) * Rows::span);
        auto *dst = copies[std::find(ids.begin(), ids.end(), node) - ids.begin()].get();
        sources[k] = dst;
        for (size_t v = k * Rows::span; v < end; ++v) {
            dst[v] = 0;
            // Sparse vertex IDs leave NOT_EXIST holes in the label array.
            const uint parent = rows.labels[v];
            if (parent >= hot.size() || (rows.skipOther && parent == rows.stride - 2))
                continue;
            const uint label = hot[parent];
            if (label == Delta::none)
                continue;
            const auto list = rows.neighbors(v, label);
            // Upper 16 bits: static cardinality (65535 means fallback).
            // Lower 16 bits: a one-sided membership filter.
            uint bits = 0;
            for (uint w : list)
                bits |= 1u << (w & 15);
            dst[v] = bits | (std::min<size_t>(65535, list.size()) << 16);
        }
    }

    // The Delta build barrier publishes a complete source for every
    // block. Each local worker pulls only blocks built on other nodes.
    void populate(const Rows &rows, const Domains &domains,
                  const std::vector<unsigned> &nodes, size_t tid) {
        const auto id = nodes[tid];
        auto *dst = copies[domains.index(id)].get();
        const size_t rank = std::count(nodes.begin(), nodes.begin() + tid, id);
        const size_t n = std::count(nodes.begin(), nodes.end(), id);
        for (size_t k = rank; k < sources.size(); k += n) {
            if (sources[k] == dst)
                continue;
            const size_t start = k * Rows::span;
            const size_t count = std::min(Rows::span, rows.vertices - start);
            std::copy_n(sources[k] + start, count, dst + start);
        }
    }
};

// Necessary support over the base graph plus all classified insertions.
// A role bit is a negative filter only. Positive candidates still use
// the exact immutable rows and the currently replayed heads.
struct Support {
    uint byLabel[16]{}, need[32]{};
    std::unique_ptr<uint[]> roles;

    void prepare(const Graph &query, size_t vertices) {
        for (uint i = 0; i < query.NumVertices(); ++i)
            if (query.vlabels_[i] >= 16)
                return;
        roles.reset(new uint[vertices]);
        for (uint i = 0; i < query.NumVertices(); ++i) {
            byLabel[query.vlabels_[i]] |= 1u << i;
            for (uint j : query.GetNeighbors(i)) {
                auto bit = 1u << query.vlabels_[j];
                need[i] |= bit | ((need[i] & bit) << 16);
            }
        }
    }
    void finish(uint v, const Rows &rows, const Delta &delta) const {
        // Sparse IDs can leave holes in the vertex label array.
        const auto label = rows.labels[v];
        if (label >= 16) {
            roles[v] = 0;
            return;
        }
        auto have = roles[v], choices = byLabel[label];
        for (auto p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
            auto bit = 1u << delta.links[p].label;
            have |= bit | ((have & bit) << 16);
        }
        for (auto m = choices; m; m &= m - 1) {
            uint i = std::countr_zero(m);
            if ((have & need[i]) != need[i])
                choices ^= 1u << i;
        }
        roles[v] = choices;
    }
};

} // namespace paracosm::safe_update
