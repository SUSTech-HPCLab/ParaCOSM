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
        bool closed = false;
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

    // The final two roles form an arm or a triangle through one
    // prefix vertex. Distinct labels within the triple prevent immediate
    // collisions. At most one earlier vertex is subtracted at lookup.
    // The index is local to its source label.
    bool compile(std::vector<Plan> &plans) {
        bool needed = false;
        for (auto &steps : plans) {
            if (steps.size() < 4)
                continue;
            size_t d = steps.size() - 2;
            auto &x = steps[d], &y = steps.back();
            if (x.back.size() != 1 || x.same.size() + y.same.size() > 1 || x.label == y.label ||
                y.back.empty() || y.back.size() > 2 || y.back.back().parent != d)
                continue;
            const auto source = x.back.front().parent;
            const bool closed = y.back.size() == 2;
            if (steps[source].label == x.label || steps[source].label == y.label ||
                (closed && y.back.front().parent != source))
                continue;
            Pattern a{x.label, y.label, closed};
            if (closed && a.last < a.middle)
                std::swap(a.last, a.middle);
            auto &group = patterns[steps[source].label];
            const size_t k = std::find(group.begin(), group.end(), a) - group.begin();
            if (k == group.size())
                group.push_back(a);
            x.summary = k + 1;
            needed = true;
        }
        return needed;
    }

    // The two predecessor lists of a new edge give its exact incoming
    // neighbourhoods. Their intersection identifies triangle closures
    // independently, even while workers build events out of order.
    template<class Match>
    static void common(const Rows &rows, const Delta &delta, uint u, uint v, uint label,
                       uint pu, uint pv, Match match) {
        auto a = rows.neighbors(u, label), b = rows.neighbors(v, label);
        if (a.size() > b.size()) {
            std::swap(a, b);
            std::swap(pu, pv);
        }
        auto visit = [&](uint w) {
            if (std::binary_search(b.begin(), b.end(), w))
                return match(w);
            for (uint i = pv; i != Delta::none; i = delta.links[i].next)
                if (delta.links[i].to == w)
                    return match(w);
        };
        for (uint w : a)
            visit(w);
        for (uint i = pu; i != Delta::none; i = delta.links[i].next)
            if (delta.links[i].label == label)
                visit(delta.links[i].to);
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
                    if (std::find(group.begin(), group.end(), a) != group.end() ||
                        std::find(group.begin(), group.end(), Pattern{a.middle, a.last, true}) != group.end())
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
                    for (auto v : rows.neighbors(u, a.middle)) {
                        if (a.closed)
                            common(rows, delta, u, v, a.last, Delta::none, Delta::none, [&](uint) { ++value; });
                        else
                            value += rows.neighbors(v, a.last).size() - (rows.labels[u] == a.last);
                    }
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
                        if (a.closed) {
                            if (a.middle == edge.label || a.last == edge.label) {
                                const uint other = edge.label == a.middle ? a.last : a.middle;
                                uint count = 0;
                                common(rows, delta, u, v, other, edge.next, reverse.next, [&](uint) { ++count; });
                                if (count)
                                    changes.push_back({s, count});
                            }
                        } else if (a.middle == edge.label) {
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
                    auto closed = std::find(group.begin(), group.end(), Pattern{edge.label, reverse.label, true});
                    if (closed != group.end()) {
                        const uint k = closed - group.begin();
                        common(rows, delta, u, v, l, edge.next, reverse.next, [&](uint w) {
                            if (slots[w] != Forest::none)
                                changes.push_back({slots[w] + k, 1});
                        });
                    }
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
