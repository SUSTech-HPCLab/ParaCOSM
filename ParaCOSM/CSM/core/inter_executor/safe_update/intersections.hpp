#pragma once

#include "delta.hpp"

namespace paracosm::safe_update {

// Full-stream domains are only a filter. A short domain is also a cheap
// source of candidates when the narrowest visible row is still very wide.
// Unlike the domains, common-neighbour counts must follow the exact prefix.
struct Intersections {
    static constexpr uint limit = 64, maxKeys = 14;
    std::array<std::vector<uint>, 32> domains;
    uint small = 0;
    // For a role with all parents bound, another pending role either
    // necessarily consumes a legal choice, is disjoint, or blocks folding.
    std::array<uint, 32> consumes{}, blocks{};
    struct Key {
        uint vertex, slot;
        bool operator==(const Key &) const = default;
    };
    std::vector<Key> keys;
    // Optional weight: a free pendant edge on one of the join roles.
    // Choose at most one edge type, capping the extra table at 128 KiB.
    uint weight = 0, pendant = 0, parent = 0;
    std::vector<std::vector<uint64_t>> weightedSeeds;
    uint bit(uint v, uint slot) const {
        for (size_t i = 0; i < keys.size(); ++i)
            if (keys[i] == Key{v, slot})
                return 1u << i;
        return 0;
    }

    struct Change {
        uint16_t before = 0, added = 0;
        uint degree = 0;
        bool increment = false;
        // Adding a typed neighbour changes exactly those intersections
        // that contain the new key and a subset of its earlier keys.
        void apply(uint *counts, uint64_t *weighted, int direction) const {
            if (added) {
                uint subset = before;
                for (;;) {
                    counts[subset | added] += direction;
                    if (degree)
                        weighted[subset | added] += uint64_t(degree) * direction;
                    if (!subset)
                        break;
                    subset = (subset - 1) & before;
                }
            }
            if (increment) {
                const uint after = before | added;
                for (uint m = after; m; m = (m - 1) & after)
                    weighted[m] += direction;
            }
        }
    };
    std::unique_ptr<Change[]> changes;
    std::vector<std::vector<uint>> seeds;

    void collect(const Rows &rows, const EdgeRuns &types, size_t threads) {
        std::vector<decltype(domains)> parts(threads);
#pragma omp parallel num_threads(threads)
        {
            auto &local = parts[omp_get_thread_num()];
            uint wanted = types.all;
#pragma omp for schedule(static)
            for (uint v = 0; v < rows.vertices; ++v)
                for (uint m = rows.masks[v] & wanted; m; m &= m - 1) {
                    uint i = std::countr_zero(m);
                    local[i].push_back(v);
                    if (local[i].size() > limit)
                        wanted &= ~(1u << i);
                }
        }
        for (uint m = types.all; m; m &= m - 1) {
            const uint i = std::countr_zero(m);
            auto &out = domains[i];
            for (const auto &part : parts) {
                if (out.size() + part[i].size() > limit) {
                    out.clear();
                    break;
                }
                out.insert(out.end(), part[i].begin(), part[i].end());
            }
            if (!out.empty())
                small |= 1u << i;
            const auto &a = types.roles[i];
            for (uint rest = types.conflict[i] & ~(1u << i); rest; rest &= rest - 1) {
                const uint j = std::countr_zero(rest);
                const auto &b = types.roles[j];
                uint common = a.adjacent & b.adjacent;
                for (; common; common &= common - 1) {
                    uint k = std::countr_zero(common);
                    if (a.slot[k] != b.slot[k])
                        break;
                }
                // Different required edge types to one parent cannot
                // coincide in a simple graph.
                if (!common) {
                    if (a.adjacent & ~b.adjacent)
                        blocks[i] |= 1u << j;
                    else
                        consumes[i] |= 1u << j;
                }
            }
        }
    }

    void build(const Rows &rows, const Delta &delta, size_t updates, size_t band, size_t threads) {
        const auto &types = *rows.runs;
        collect(rows, types, threads);
        if (!small || updates > (1u << 22))
            return;
        // A unique terminal type cannot also be an edge from this
        // parent to a bound neighbour. Disjoint domains certify that
        // its leaf never consumes a choice for any other role.
        if (rows.vertices < (1u << 24))
            for (uint m = types.all & ~types.internal; m; m &= m - 1) {
                const uint j = std::countr_zero(m);
                const uint i = std::countr_zero(types.roles[j].adjacent);
                const auto others = types.roles[i].adjacent ^ (1u << j);
                if (!others || (others & ~small) || (types.conflict[j] & ~(1u << j)))
                    continue;
                const uint slot = types.roles[j].slot[i];
                uint uses = 0;
                for (auto [a, b] : types.anchors)
                    uses += types.roles[a].slot[b] == slot;
                if (uses == 1) {
                    pendant = 1u << j;
                    parent = 1u << i;
                    weight = slot;
                    break;
                }
            }
        // Only index rows that can occur together in a join. Keep the
        // mutable histogram at or below 64 KiB per worker.
        std::vector<Key> candidates;
        for (uint m = types.internal; m; m &= m - 1) {
            const auto &role = types.roles[std::countr_zero(m)];
            auto parents = role.adjacent;
            if ((m & (0u - m)) == parent)
                parents ^= pendant;
            if (parents & ~small)
                continue;
            for (uint p = parents; p; p &= p - 1) {
                uint i = std::countr_zero(p);
                for (uint v : domains[i])
                    candidates.push_back({v, role.slot[i]});
            }
        }
        auto width = [&](Key k) { return rows.neighbors(k.vertex, k.slot).size(); };
        std::stable_sort(candidates.begin(), candidates.end(),
                         [&](Key a, Key b) { return width(a) > width(b); });
        for (auto k : candidates) {
            if (!bit(k.vertex, k.slot))
                keys.push_back(k);
            if (keys.size() == maxKeys)
                break;
        }
        if (keys.empty() || (!weight && keys.size() < 2)) {
            weight = 0;
            keys.clear();
            return;
        }
        changes.reset(new Change[2 * updates]);
        std::vector<uint16_t> mask(rows.vertices);
        for (auto k : keys) {
            const uint flag = bit(k.vertex, k.slot);
            for (uint v : rows.neighbors(k.vertex, k.slot))
                mask[v] |= flag;
        }
#pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t p = 0; p < 2 * updates; ++p) {
            const auto &edge = delta.links[p];
            changes[p].added = bit(delta.links[p ^ 1].to, types.code(0, 0, edge.edge));
        }
        const size_t size = size_t{1} << keys.size();
        // Superset sum of the initial exact signatures.
        std::vector<uint> counts(size);
        std::vector<uint> degree;
        std::vector<uint64_t> weighted;
        if (weight) {
            weighted.resize(size);
            degree.resize(rows.vertices);
#pragma omp parallel for num_threads(threads) schedule(static)
            for (uint v = 0; v < rows.vertices; ++v)
                degree[v] = rows.labels[v] == 0 ? rows.neighbors(v, weight).size() : 0;
        }
        for (size_t v = 0; v < mask.size(); ++v) {
            ++counts[mask[v]];
            if (weight)
                weighted[mask[v]] += degree[v];
        }
        for (size_t b = 1; b < size; b *= 2)
            for (size_t m = 0; m < size; ++m)
                if (!(m & b)) {
                    counts[m] += counts[m | b];
                    if (weight)
                        weighted[m] += weighted[m | b];
                }
        seeds.push_back(counts);
        if (weight)
            weightedSeeds.push_back(weighted);
        size_t work = 0;
        for (size_t j = 0; j < updates; ++j) {
            for (size_t p = 2 * j; p < 2 * j + 2; ++p) {
                auto &change = changes[p];
                change.increment = weight && delta.links[p].edge == types.edge[weight];
                if (change.added || change.increment) {
                    const uint v = delta.links[p].to;
                    change.before = mask[v];
                    mask[v] |= change.added;
                    if (weight) {
                        change.degree = degree[v];
                        degree[v] += change.increment;
                    }
                    work += 1u << std::popcount(mask[v]);
                    if (work > (1u << 24)) {
                        // Too many overlapping keys. Keep only tiny
                        // domains and fall back to ordinary DFS.
                        changes.reset();
                        keys.clear();
                        weight = 0;
                        seeds.clear();
                        weightedSeeds.clear();
                        return;
                    }
                    change.apply(counts.data(), weighted.data(), 1);
                }
            }
            if ((j + 1) % band == 0 || j + 1 == updates) {
                seeds.push_back(counts);
                if (weight)
                    weightedSeeds.push_back(weighted);
            }
        }
    }
};

} // namespace paracosm::safe_update
