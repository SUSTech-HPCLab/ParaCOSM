#pragma once

#include "intersections.hpp"
#include <numeric>

namespace paracosm::safe_update {

struct SmallBindings {
    using Wide = unsigned __int128;
    using Binding = std::array<uint, 32>;
    uint fixed = 0;
    std::vector<Binding> bindings;

    void bind(const Intersections &index, uint pending, Binding &values) {
        if (!pending) {
            bindings.push_back(values);
            return;
        }
        const uint i = std::countr_zero(pending);
        for (uint x : index.domains[i]) {
            uint other = fixed ^ pending;
            while (other && values[std::countr_zero(other)] != x)
                other &= other - 1;
            if (!other) {
                values[i] = x;
                bind(index, pending & (pending - 1), values);
            }
        }
    }

    bool collect(const Intersections &index, const EdgeRuns &types, bool allowEmpty = false) {
        size_t product = 1;
        for (uint m = index.small; m; m &= m - 1) {
            uint i = std::countr_zero(m);
            if (index.domains[i].size() <= 16) {
                fixed |= 1u << i;
                product *= index.domains[i].size();
                if (product > 64)
                    return false;
            }
        }
        const uint free = types.all ^ fixed;
        if ((!fixed && !allowEmpty) || !free || std::popcount(free) > (allowEmpty ? 10 : 9))
            return false;
        for (uint m = fixed; m; m &= m - 1) {
            uint i = std::countr_zero(m);
            if ((types.conflict[i] & free) || (types.roles[i].adjacent & fixed))
                return false;
        }
        Binding values{};
        bind(index, fixed, values);
        return !bindings.empty();
    }
};

// A small independent separator can turn a typed join into a set of
// spokes. Each spoke may also require an edge to a common free centre
// and have private leaves. Only the spokes can collide after binding the
// separator. Full-stream masks certify disjointness, never visibility.
struct Separator : SmallBindings {
    static constexpr uint width = 5, maxDegree = 128;
    uint center = 0, leaves = 0, spokes = 0, local = 0;
    uint required[width]{}, leaf[width]{}, eligible[17]{}, count = 0;
    uint roles[width]{}, centers = 0;
    std::vector<uint> candidates, id;

    // Möbius inversion on partitions of the spokes enforces injectivity.
    // A block means all its roles choose the SAME vertex. Blocks touching
    // the centre share its binding. The other factors are global.
    struct Term {
        int coefficient = 1;
        uint8_t inner[width]{}, outer[width]{}, ni = 0, no = 0;
        static Wide product(const uint64_t *mass, const uint8_t *blocks, uint n) {
            Wide v = 1;
            for (uint i = 0; i < n; ++i)
                v *= mass[blocks[i]];
            return v;
        }
    };
    std::vector<Term> terms;
    void compile(const EdgeRuns &types, uint rest, Term t) {
        if (!rest) {
            terms.push_back(t);
            return;
        }
        // Pick the block containing the lowest remaining role once.
        const uint first = rest & -rest;
        for (uint b = rest; b; b = (b - 1) & rest) {
            if (!(b & first))
                continue;
            // A block assigns all its roles to one data vertex. A pair
            // of disjoint full-stream domains makes the entire term zero.
            uint common = ~0u, needed = 0;
            for (uint m = b; m; m &= m - 1) {
                uint mask = roles[std::countr_zero(m)];
                common &= types.conflict[std::countr_zero(mask)];
                needed |= mask;
            }
            if (needed & ~common)
                continue;
            Term next = t;
            for (int k = 1; k < std::popcount(b); ++k)
                next.coefficient *= -k;
            if (b & local)
                next.inner[next.ni++] = b;
            else
                next.outer[next.no++] = b;
            compile(types, rest ^ b, next);
        }
    }

    bool decompose(const Intersections &index, const EdgeRuns &types) {
        if (!collect(index, types))
            return false;
        const uint free = types.all ^ fixed;
        for (uint m = free & types.internal; m; m &= m - 1) {
            uint c = std::countr_zero(m);
            if ((types.roles[c].adjacent & fixed) || (types.conflict[c] & ~(1u << c)))
                continue;
            center = 1u << c;
            leaves = 0;
            for (uint a = free & ~types.internal; a; a &= a - 1) {
                uint l = std::countr_zero(a);
                if (!(types.roles[l].adjacent & (fixed | center)) && types.conflict[l] == (1u << l))
                    leaves |= 1u << l;
            }
            spokes = free & ~(center | leaves);
            if (std::popcount(spokes) > int(width) || std::popcount(leaves) > 3)
                continue;
            uint a = spokes;
            while (a && !(types.roles[std::countr_zero(a)].adjacent & spokes))
                a &= a - 1;
            if (a)
                continue;
            for (a = spokes; a; a &= a - 1) {
                uint i = std::countr_zero(a);
                const auto &r = types.roles[i];
                roles[count] = 1u << i;
                required[count] = r.adjacent & fixed;
                leaf[count] = r.adjacent & leaves;
                if (r.adjacent & center) {
                    eligible[r.slot[c]] |= 1u << count;
                    local |= 1u << count;
                }
                ++count;
            }
            compile(types, (1u << count) - 1, {});
            return !bindings.empty();
        }
        return false;
    }

    size_t parts = 0;
    bool prepare(const Intersections &index, const Rows &rows, const Delta &delta,
                 size_t n, size_t threads, uint64_t visits) {
        if (n < 8192 || rows.vertices > (1u << 24) || !decompose(index, *rows.runs))
            return false;
        const size_t tuples = bindings.size();
        if (n > (1u << 25) / tuples)
            return false;
        // Boundaries are independent of the DFS replay snapshots. A
        // binding needs enough updates to amortize each extra partition.
        parts = std::min(std::max<size_t>(1, n / 8192), (threads + tuples - 1) / tuples);
        // Bound the duplicated scans, per-binding partial results and
        // centre tables. Reject broad spokes before the first search.
        if (visits < tuples * (n + rows.vertices))
            return false;
        // Count and compact in fixed blocks so the centre ids and
        // spoke scan order are deterministic across OpenMP team sizes.
        constexpr size_t block = 4096;
        const size_t blocks = (rows.vertices + block - 1) / block;
        std::vector<size_t> centerOffset(blocks + 1), spokeOffset(blocks + 1);
        id.resize(rows.vertices);
        uint biggest = 0;
#pragma omp parallel for num_threads(threads) schedule(static) reduction(max : biggest)
        for (size_t i = 0; i < blocks; ++i) {
            const size_t end = std::min(rows.vertices, (i + 1) * block);
            uint c = 0, p = 0;
            for (uint x = i * block; x < end; ++x) {
                c += (rows.masks[x] & center) != 0;
                if (!(rows.masks[x] & spokes))
                    continue;
                ++p;
                auto off = rows.offsets.get() + x * rows.stride;
                uint degree = off[rows.runs->maxWidth + 1] - off[1];
                for (auto link = delta.scratch[x]; link != Delta::none && degree <= maxDegree;
                     link = delta.links[link].next)
                    ++degree;
                biggest = std::max(biggest, degree);
            }
            centerOffset[i + 1] = c;
            spokeOffset[i + 1] = p;
        }
        if (biggest > maxDegree)
            return false;
        std::partial_sum(centerOffset.begin(), centerOffset.end(), centerOffset.begin());
        std::partial_sum(spokeOffset.begin(), spokeOffset.end(), spokeOffset.begin());
        centers = centerOffset.back();
        candidates.resize(spokeOffset.back());
#pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t i = 0; i < blocks; ++i) {
            const size_t end = std::min(rows.vertices, (i + 1) * block);
            uint c = centerOffset[i], p = spokeOffset[i];
            for (uint x = i * block; x < end; ++x) {
                if (rows.masks[x] & center)
                    id[x] = c++;
                if (rows.masks[x] & spokes)
                    candidates[p++] = x;
            }
        }
        if (!centers || candidates.empty() ||
            size_t(centers + 1) * (1u << count) * tuples > (1u << 27))
            return false;
        parts = std::min(parts, (size_t{1} << 27) / (size_t(centers + 1) * (1u << count) * tuples));
        // Per-block sums fit in 64 bits (2^24 * 128^3). Products
        // and signed inclusion-exclusion are modulo 2^128. The final
        // nonnegative difference fits exactly by this conservative bound.
        // Given one adjacent spoke, the centre has at most its
        // degree many choices, even when its full domain is huge.
        Wide bound = Wide(std::min(centers, biggest)) * bindings.size();
        for (uint m = spokes | leaves; m; m &= m - 1) {
            size_t choices = (leaves & (m & -m)) ? biggest : candidates.size();
            if (__builtin_mul_overflow(bound, Wide(choices), &bound))
                return false;
        }
        return true;
    }

    struct Row {
        uint8_t slots[32]{}, degrees[32]{};
        struct Neighbor { uint id, mask; };
        Neighbor adjacent[maxDegree];
        uint n = 0;
    };
    using Weights = std::array<uint64_t, width>;

    struct State {
        const Separator &s;
        const Rows &rows;
        const Delta &delta;
        const Binding &bound;
        std::vector<uint64_t> tables;
        uint64_t *global;
        std::vector<Wide> sums;

        State(const Separator &plan, const Rows &rows, const Delta &delta, const Binding &values)
            : s(plan), rows(rows), delta(delta), bound(values),
              tables(size_t(s.centers + 1) << s.count), global(table(s.centers)), sums(s.terms.size()) {}

        void add(Row &r, uint y, uint slot) const {
            const uint mask = rows.masks[y];
            if (mask & s.center) {
                if (s.eligible[slot])
                    r.adjacent[r.n++] = {s.id[y], s.eligible[slot]};
            } else if (mask & s.leaves) {
                const uint l = std::countr_zero(mask & s.leaves);
                const auto &role = rows.runs->roles[l];
                if (role.slot[std::countr_zero(role.adjacent)] == slot)
                    ++r.degrees[l];
            } else {
                for (uint m = mask & s.fixed; m; m &= m - 1) {
                    uint i = std::countr_zero(m);
                    if (bound[i] == y)
                        r.slots[i] = slot;
                }
            }
        }

        void read(Row &r, uint x, uint head) const {
            auto &types = *rows.runs;
            for (uint slot = 1; slot <= types.maxWidth; ++slot)
                for (uint y : rows.neighbors(x, slot))
                    add(r, y, slot);
            while (head != Delta::none) {
                auto link = delta.links[head];
                add(r, link.to, types.code(0, 0, link.edge));
                head = link.next;
            }
        }

        Weights weights(const Row &r, uint mask) const {
            Weights w{};
            for (uint i = 0; i < s.count; ++i) {
                if (!(mask & s.roles[i]))
                    continue;
                const auto &role = rows.runs->roles[std::countr_zero(s.roles[i])];
                uint m = s.required[i];
                while (m && role.slot[std::countr_zero(m)] == r.slots[std::countr_zero(m)])
                    m &= m - 1;
                if (!m) {
                    w[i] = 1;
                    for (uint a = s.leaf[i]; a; a &= a - 1)
                        w[i] *= r.degrees[std::countr_zero(a)];
                }
            }
            return w;
        }

        // Add/subtract one spoke vertex's contribution to every possible
        // block. For a local block all centre constraints must use the
        // same typed edge. Global blocks must be counted only once.
        void update(uint64_t *mass, const Weights &w, uint allowed, bool insert) const {
            uint live = 0;
            for (uint i = 0; i < s.count; ++i)
                if (w[i])
                    live |= 1u << i;
            live &= ~s.local | allowed;
            if (allowed && !(live & allowed))
                return;
            for (uint a = live; a; a = (a - 1) & live) {
                if (allowed && !(a & allowed))
                    continue;
                uint64_t v = 1;
                for (uint b = a; b; b &= b - 1)
                    v *= w[std::countr_zero(b)];
                mass[a] += insert ? v : -v;
            }
        }
        void aggregate(const uint64_t *table, bool insert) {
            for (size_t i = 0; i < sums.size(); ++i) {
                const auto &t = s.terms[i];
                Wide v = Term::product(table, t.inner, t.ni);
                sums[i] += insert ? v : -v;
            }
        }
        Wide total() const {
            Wide v = 0;
            for (size_t i = 0; i < sums.size(); ++i) {
                const auto &t = s.terms[i];
                v += t.coefficient * sums[i] * Term::product(global, t.outer, t.no);
            }
            return v;
        }
        uint64_t *table(uint i) { return tables.data() + (size_t(i) << s.count); }

        void base(size_t part) {
            size_t begin = s.candidates.size() * part / s.parts;
            size_t end = s.candidates.size() * (part + 1) / s.parts;
            for (size_t p = begin; p < end; ++p) {
                uint x = s.candidates[p];
                Row r;
                read(r, x, Delta::none);
                auto w = weights(r, rows.masks[x]);
                update(global, w, 0, true);
                for (uint i = 0; i < r.n; ++i)
                    update(table(r.adjacent[i].id), w, r.adjacent[i].mask, true);
            }
        }

        // Each incoming edge can change exactly one spoke row, since
        // the spoke and hub domains are disjoint. Its predecessor head
        // gives the exact old row, even in a nonzero replay partition.
        template<bool measure>
        bool advance(size_t j) {
            auto pair = delta.links.get() + 2 * j;
            uint side = (rows.masks[pair[0].to] & s.spokes) ? 1 : 0;
            uint x = pair[side ^ 1].to, mask = rows.masks[x];
            auto link = pair[side];
            uint y = link.to, target = rows.masks[y];
            if (!(mask & s.spokes) || !(target & (s.fixed | s.center | s.leaves)))
                return false;
            uint slot = rows.runs->code(0, 0, link.edge);
            Row r;
            read(r, x, link.next);
            auto old = weights(r, mask);
            if (target & s.center) {
                if (!s.eligible[slot])
                    return false;
                auto *row = table(s.id[y]);
                if constexpr (measure) aggregate(row, false);
                update(row, old, s.eligible[slot], true);
                if constexpr (measure) aggregate(row, true);
            } else {
                add(r, y, slot);
                auto next = weights(r, mask);
                if (old == next)
                    return false;
                update(global, old, 0, false);
                update(global, next, 0, true);
                for (uint i = 0; i < r.n; ++i) {
                    auto [id, allowed] = r.adjacent[i];
                    auto *row = table(id);
                    if constexpr (measure) aggregate(row, false);
                    update(row, old, allowed, false);
                    update(row, next, allowed, true);
                    if constexpr (measure) aggregate(row, true);
                }
            }
            return true;
        }
    };

    // A spoke row has its own immutable predecessor chain. Hence a block
    // of insertions has an additive effect on the masses, even though the
    // final match count is nonlinear. Compute that effect independently
    // of the starting table, then scan before evaluating any products.
    using States = std::vector<std::unique_ptr<State>>;
    void scan(States &states, bool reduceBase) const {
        const size_t words = size_t(centers + 1) << count;
        constexpr size_t tile = 256;
        const size_t blocks = (words + tile - 1) / tile;
#pragma omp for schedule(static)
        for (size_t k = 0; k < blocks * bindings.size(); ++k) {
            const size_t first = k / blocks * parts;
            const size_t lo = k % blocks * tile, hi = std::min(words, lo + tile);
            for (size_t i = 1; i < parts; ++i) {
                auto *prev = states[first + (reduceBase ? 0 : i - 1)]->tables.data();
                auto *cur = states[first + i]->tables.data();
                for (size_t j = lo; j < hi; ++j) {
                    if (reduceBase) {
                        prev[j] += cur[j];
                        cur[j] = 0;
                    } else {
                        cur[j] += prev[j];
                    }
                }
            }
        }
    }

    template<class Count, class Done>
    size_t run(const Rows &rows, const Delta &delta, size_t n, size_t cap,
               std::atomic_bool &stop, size_t threads, Count *counts, std::vector<size_t> &jobs, Done done) const {
        States states(parts * bindings.size());
        const Wide ceiling = cap == SIZE_MAX ? Wide(~Count{0}) : cap;
        std::unique_ptr<Count[]> partial(new Count[n * bindings.size()]);
#pragma omp parallel num_threads(threads)
        {
            if (parts > 1) {
#pragma omp for schedule(static)
                for (size_t k = 0; k < states.size(); ++k) {
                    states[k] = std::make_unique<State>(*this, rows, delta, bindings[k / parts]);
                    states[k]->base(k % parts);
                }
                scan(states, true);
#pragma omp for schedule(static)
                for (size_t k = 0; k < states.size(); ++k) {
                    size_t part = k % parts;
                    if (part)
                        for (size_t j = n * (part - 1) / parts; j < n * part / parts && !stop; ++j)
                            states[k]->advance<false>(j);
                }
                scan(states, false);
            }
#pragma omp for schedule(dynamic, 1) nowait
            for (size_t k = 0; k < states.size(); ++k) {
                if (stop)
                    continue;
                size_t first = n * (k % parts) / parts, end = n * (k % parts + 1) / parts;
                // A whole binding can build and consume its private
                // state immediately without a cross-team barrier.
                if (parts == 1) {
                    states[k] = std::make_unique<State>(*this, rows, delta, bindings[k]);
                    states[k]->base(0);
                }
                State &state = *states[k];
                for (uint c = 0; c < centers; ++c)
                    state.aggregate(state.table(c), true);
                Wide last = state.total();
                Count *out = partial.get() + k / parts * n;
                for (size_t j = first; j < end && !stop; ++j) {
                    Wide next = state.advance<true>(j) ? state.total() : last;
                    out[j] = std::min(ceiling, next - last);
                    last = next;
                }
                states[k].reset();
                size_t length = end - first;
                jobs[omp_get_thread_num()] += length / bindings.size() +
                    (k / parts < length % bindings.size());
            }
            done(omp_get_thread_num());
        }
        if (stop)
            return 0;
#pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t j = 0; j < n; ++j) {
            Wide v = 0;
            for (size_t i = 0; i < bindings.size(); ++i)
                v += std::min<Wide>(ceiling - v, partial[i * n + j]);
            counts[j] = v;
        }
        return n;
    }
};

} // namespace paracosm::safe_update
