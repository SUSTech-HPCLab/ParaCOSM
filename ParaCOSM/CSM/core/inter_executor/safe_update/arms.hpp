#pragma once

#include "forest.hpp"
#include "delta.hpp"

namespace paracosm::safe_update {

// Cache two-hop counts only when injectivity inside the arm reduces
// to excluding the immediate return. A cache hit replaces a whole
// inner loop. The base graph and both orientations of each insertion
// contribute separately, always via predecessor lists.
struct Arms {
    struct Pattern {
        uint middle, last;
        bool operator==(const Pattern &) const = default;
    };
    std::array<std::vector<Pattern>, 16> patterns;
    std::vector<uint> slots;
    struct Add { uint slot, amount; };
    std::vector<std::vector<Add>> events;
    std::vector<std::vector<uint64_t>> seeds;

    void compile(std::vector<Forest> &forest) {
        for (auto &tree : forest)
            for (auto &n : tree.nodes) {
                if (!std::has_single_bit(n.children) || n.conflicts)
                    continue;
                auto &leaf = tree.nodes[std::countr_zero(n.children)];
                if (leaf.children || leaf.conflicts || &tree.nodes[leaf.parent] != &n)
                    continue;
                const auto label = tree.nodes[n.parent].label;
                if (leaf.reserved != (leaf.label == label))
                    continue;
                auto &group = patterns[label];
                Pattern a{n.label, leaf.label};
                n.arm = std::find(group.begin(), group.end(), a) - group.begin();
                if (n.arm == group.size())
                    group.push_back(a);
            }
    }

    void build(const Rows &rows, const Delta &delta, size_t updates, size_t band, size_t threads) {
        constexpr size_t block = 4096;
        const size_t n = rows.vertices, blocks = (n + block - 1) / block;
        // A dense update burst at one vertex can produce quadratic
        // predecessor walks. Bound the total work before materializing
        // events. Every old first hop contributes at most once per link.
        uint64_t cost = 0;
#pragma omp parallel for num_threads(threads) schedule(static) reduction(+ : cost)
        for (size_t v = 0; v < n; ++v) {
            uint64_t degree = 0;
            for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
                ++degree;
                cost += patterns[delta.links[p].label].size();
                const Pattern a{rows.labels[v], delta.links[p].label};
                for (uint l = 0; l + 1 < rows.stride; ++l) {
                    const auto &group = patterns[l];
                    if (std::find(group.begin(), group.end(), a) != group.end())
                        cost += rows.neighbors(v, l).size();
                }
            }
            cost += degree * degree;
        }
        if (cost > (1u << 24))
            return;
        slots.resize(n);
        std::vector<size_t> offsets(blocks + 1);
#pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t b = 0; b < blocks; ++b) {
            size_t used = 0;
            for (size_t u = b * block; u < std::min(n, (b + 1) * block); ++u) {
                slots[u] = Forest::none;
                const auto &group = patterns[rows.labels[u]];
                for (auto pattern : group)
                    if (rows.neighbors(u, pattern.middle).size() >= 8) {
                        slots[u] = used;
                        used += group.size();
                        break;
                    }
            }
            offsets[b + 1] = used;
        }
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        if (!offsets.back() || offsets.back() > (1u << 19))
            return;
        std::vector<uint64_t> sums(offsets.back());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (size_t b = 0; b < blocks; ++b) {
            for (size_t u = b * block; u < std::min(n, (b + 1) * block); ++u) {
                if (slots[u] == Forest::none)
                    continue;
                uint s = slots[u] += offsets[b];
                for (auto a : patterns[rows.labels[u]]) {
                    uint64_t value = 0;
                    for (auto v : rows.neighbors(u, a.middle))
                        value += rows.neighbors(v, a.last).size() - (rows.labels[u] == a.last);
                    sums[s++] = value;
                }
            }
        }
        events.resize(updates);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 256)
        for (size_t j = 0; j < updates; ++j) {
            auto &changes = events[j];
            for (size_t p = 2 * j; p < 2 * j + 2; ++p) {
                const auto &edge = delta.links[p], &reverse = delta.links[p ^ 1];
                // New first hop u -> v. Every previously visible second
                // hop from v is valid since u was not a neighbour yet.
                const uint u = reverse.to, v = edge.to;
                if (slots[u] != Forest::none) {
                    uint s = slots[u];
                    for (auto a : patterns[reverse.label]) {
                        if (a.middle == edge.label) {
                            uint degree = rows.neighbors(v, a.last).size();
                            for (uint i = reverse.next; i != Delta::none; i = delta.links[i].next)
                                degree += delta.links[i].label == a.last;
                            if (degree)
                                changes.push_back({s, degree});
                        }
                        ++s;
                    }
                }
                // New last hop v -> u contributes to each older first hop.
                for (uint l = 0; l + 1 < rows.stride; ++l) {
                    const auto &group = patterns[l];
                    auto it = std::find(group.begin(), group.end(), Pattern{edge.label, reverse.label});
                    if (it == group.end())
                        continue;
                    const uint k = it - group.begin();
                    auto add = [&](uint w) {
                        if (slots[w] != Forest::none)
                            changes.push_back({slots[w] + k, 1});
                    };
                    for (uint w : rows.neighbors(v, l))
                        add(w);
                    for (uint i = reverse.next; i != Delta::none; i = delta.links[i].next)
                        if (delta.links[i].label == l)
                            add(delta.links[i].to);
                }
            }
        }
        seeds.push_back(sums);
        for (size_t j = 0; j < updates; ++j) {
            for (auto [s, value] : events[j])
                sums[s] += value;
            if ((j + 1) % band == 0 || j + 1 == updates)
                seeds.push_back(sums);
        }
    }
};

} // namespace paracosm::safe_update
