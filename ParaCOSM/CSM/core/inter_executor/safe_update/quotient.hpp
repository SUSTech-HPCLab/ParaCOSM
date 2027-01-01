#pragma once

#include "separator.hpp"
#include "cycle_pairs.hpp"
#include "sparse_core.hpp"
#include <map>
#include <unordered_map>
#include <utility>
#include <memory>

namespace paracosm::safe_update {

// Quotient the pattern by possible equalities after binding an optional
// small separator. A term consists of tree products and at most one
// weighted cyclic core. If any nonzero term exceeds the limits, discard
// the entire plan and use ordinary anchored search.
struct Quotient : SmallBindings {
    static constexpr uint limit = 10, maxTerms = 256;
#include "quotient_view.inl"

    struct Leaf {
        uint column, roles, slot;
        std::vector<uint> base;
    };
    std::vector<Leaf> leaves;
    struct Arc {
        Wide value;
        uint vertex;
        bool operator<(const Arc &b) const { return vertex < b.vertex; }
    };
    using Bridge = std::vector<std::vector<Arc>>;
    struct Node {
        std::shared_ptr<const Bridge> bridge;
        std::shared_ptr<const std::vector<Wide>> factor;
        uint leaf = UINT32_MAX;
        uint roles = 0, column = 0, parent = limit, children = 0, required = 0;
        uint8_t slot[32]{}, up = 0;
    };
    using Core = SparseCore<limit>;
    struct Triple {
        uint a, b, c, inner, outer, cross;
        bool symmetric = false;
        uint reuse = 0;
        std::vector<uint> baseIds;
        std::vector<std::pair<uint, uint>> ranges;
        CyclePairs pairs, triples, other;
        std::vector<uint> first, next, opposite;
        size_t bytes(size_t third) const {
            const auto count = triples.keys.size() * std::popcount(inner) +
                               pairs.keys.size() * std::popcount(outer) +
                               other.keys.size() * std::popcount(cross);
            return sizeof(Wide) * (count + (cross ? other.keys.size() : outer ? pairs.keys.size() : third));
        }
    };
    struct Tree {
        std::shared_ptr<const Triple> triple;
        Node nodes[limit];
        uint order[limit]{}, size = 0, roots = 0;
        int sign = 1;
        uint core = 0, adjacent[limit]{}, replay = 0, live = 0;
        // Endpoints followed by path interiors. A triangle has one
        // interior and one direct edge (path[3] == limit).
        uint ways = 2;
        std::array<uint, limit + 1> path;
        Tree() { path.fill(limit); }
        uint anchor = limit, folded = 0;
        uint pivotSide = limit;
        size_t incidences = 0;
        bool open = false;
        // An active cycle can feed its endpoint marginal into a tree.
        bool lifted() const { return anchor != limit && !folded; }
        std::shared_ptr<const std::vector<Wide>> marginal;
        std::shared_ptr<CyclePairs> pairs;
        std::shared_ptr<Core> sparse;
        bool empty() const {
            if (triple)
                return triple->triples.keys.empty();
            return sparse ? sparse->tuples.empty() : pairs && pairs->keys.empty();
        }

        uint edge(uint i, uint j) const {
            return nodes[i].slot[std::countr_zero(nodes[j].roles)];
        }
        bool changing(uint i) const {
            return nodes[i].required || nodes[i].children || nodes[i].factor || nodes[i].bridge;
        }
    };
    struct Column {
        std::vector<uint> vertices;
        std::unique_ptr<uint[]> id;
        uint maximum[17]{};
        uint common = UINT32_MAX; // role bits present on every candidate
    };
    std::array<Column, 32> columns;
    bool raw = false;
    size_t blocks = 0, eliminated = 0, fillPairs = 0;
    size_t reusedFactors = 0, workspace = 0, bridges = 0, projected = 0;
    double blockMs = 0, supportMs = 0;
    std::vector<Tree> terms;
    struct Job {
        size_t task, slice, parts, cost;
    };
    std::vector<Job> schedule;
    size_t merged = 0, rerooted = 0, lifted = 0;
    size_t workers = 0, partitions = 1, cycles = 0, cached = 0;
    size_t folded = 0, open = 0, sparse = 0, shared = 0;

    // Share one traversal of each row between all eligible roles. Stable
    // block offsets let the full team build even a single large column.
    void buildColumns(const View &rows, const Delta &delta, uint free, size_t threads) {
        constexpr size_t block = 4096;
        size_t blocks = (rows.vertices + block - 1) / block;
        using Histogram = std::array<uint, 32>;
        std::vector<Histogram> offsets(blocks + 1);
#pragma omp parallel num_threads(threads)
        {
            uint largest[32][17]{};
            std::array<uint, 32> common;
            common.fill(UINT32_MAX);
#pragma omp for schedule(static)
            for (size_t b = 0; b < blocks; ++b) {
                auto &counts = offsets[b + 1];
                const size_t end = std::min(rows.vertices, (b + 1) * block);
                for (size_t v = b * block; v < end; ++v) {
                    uint mask = rows.masks[v] & free;
                    if (!mask)
                        continue;
                    uint degree[17]{};
                    for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next)
                        ++degree[rows.slot(v, delta.links[p].to, delta.links[p].edge)];
                    for (uint c = 1; c <= rows.runs->maxWidth; ++c)
                        degree[c] += rows.neighbors(v, c).size();
                    for (; mask; mask &= mask - 1) {
                        uint i = std::countr_zero(mask);
                        ++counts[i];
                        common[i] &= rows.masks[v];
                        for (uint c = 1; c <= rows.runs->maxWidth; ++c)
                            largest[i][c] = std::max(largest[i][c], degree[c]);
                    }
                }
            }
#pragma omp critical(quotient_width)
            for (uint m = free; m; m &= m - 1) {
                uint i = std::countr_zero(m);
                for (uint c = 1; c <= rows.runs->maxWidth; ++c)
                    columns[i].maximum[c] = std::max(columns[i].maximum[c], largest[i][c]);
                columns[i].common &= common[i];
            }
#pragma omp for schedule(dynamic)
            for (int i = 0; i < 32; ++i) {
                if (!(free & (1u << i)))
                    continue;
                for (size_t b = 0; b < blocks; ++b)
                    offsets[b + 1][i] += offsets[b][i];
                columns[i].vertices.resize(offsets.back()[i]);
                // Only vertices with this role have an id. All readers
                // must test their role mask before indexing the column.
                columns[i].id.reset(new uint[rows.vertices]);
            }
#pragma omp for schedule(static)
            for (size_t b = 0; b < blocks; ++b) {
                auto next = offsets[b];
                const size_t end = std::min(rows.vertices, (b + 1) * block);
                for (uint v = b * block; v < end; ++v)
                    for (uint m = rows.masks[v] & free; m; m &= m - 1) {
                        uint i = std::countr_zero(m);
                        columns[i].vertices[next[i]] = v;
                        columns[i].id[v] = next[i]++;
                    }
            }
        }
    }

#include "triple_plan.inl"
#include "core_plan.inl"

#include "partitions.inl"

    // A leaf without gates always sends a unit weight along its edges.
    // Gather its base message once, shared across terms, bindings and
    // slices. Tile by parent vertex so a single column can use the team.
    void prepareLeaves(const View &rows, size_t threads) {
        std::map<std::array<uint, 3>, uint> ids;
        std::vector<std::pair<uint, size_t>> tiles;
        constexpr size_t tile = 2048;
        size_t budget = (size_t{256} << 20) / sizeof(uint);
        for (auto &tree : terms) {
            for (uint i = 0; i < tree.size; ++i) {
                auto &node = tree.nodes[i];
                if (node.parent == limit || i == tree.anchor || tree.changing(i) || (tree.folded & (1u << i)))
                    continue;
                const uint col = tree.nodes[node.parent].column;
                size_t size = columns[col].vertices.size();
                const std::array<uint, 3> key{col, node.roles, node.up};
                if (auto it = ids.find(key); it != ids.end()) {
                    node.leaf = it->second;
                    continue;
                }
                if (size > budget)
                    continue;
                budget -= size;
                node.leaf = ids[key] = leaves.size();
                leaves.push_back({col, node.roles, node.up, std::vector<uint>(size)});
                for (size_t k = 0; k < size; k += tile)
                    tiles.emplace_back(node.leaf, k);
            }
        }
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (size_t job = 0; job < tiles.size(); ++job) {
            auto [id, first] = tiles[job];
            auto &leaf = leaves[id];
            const auto &v = columns[leaf.column].vertices;
            for (size_t k = first; k < std::min(first + tile, v.size()); ++k) {
                uint sum = 0;
                for (uint x : rows.neighbors(v[k], leaf.slot))
                    sum += (rows.masks[x] & leaf.roles) == leaf.roles;
                leaf.base[k] = sum;
            }
        }
    }

#include "quotient_cost.inl"
#include "blocked.inl"
#include "block_plan.inl"
#include "messages.inl"

    bool prepare(const Intersections &index, const View &rows, const Delta &delta, size_t n,
                 size_t threads, uint64_t visits) {
        if (n < 8192 || n > (1u << 22) || rows.vertices > (1u << 23))
            return false;
        const auto &types = *rows.runs;
        if (!collect(index, types, true)) {
            // A large Cartesian product of fixed domains, or adjacency
            // between fixed roles, can still admit an unbound quotient.
            if (std::popcount(types.all) > int(limit))
                return false;
            fixed = 0;
            bindings.assign(1, Binding{});
        }
        if (visits < 2 * bindings.size() * (rows.vertices + n))
            return false;
        uint free = types.all ^ fixed;
        if (std::popcount(free) < 3)
            return false;
        // One private leaf on an otherwise independent set is
        // already covered by the cheaper weighted histogram.
        uint endpoints = 0;
        for (uint m = free; m; m &= m - 1)
            if (types.roles[std::countr_zero(m)].adjacent & free)
                endpoints |= m & -m;
        if (std::popcount(endpoints) == 2) {
            for (uint m = endpoints & ~types.internal; m; m &= m - 1)
                if (types.conflict[std::countr_zero(m)] == (m & -m))
                    return false;
        }
        buildColumns(rows, delta, free, threads);
        Tree tree;
        Classes classes(types, columns, free);
        if (!enumerate(types, tree, free, classes) || terms.empty())
            return false;
        if (terms.size() > 1)
            mergeEquivalent(free);
        // The final term (no identifications) bounds the number
        // of distinct matches. Arithmetic in the quotient is modulo
        // 2^128 and only the final, nonnegative delta is saturated.
        if (!fits(terms.back()))
            return false;
        reduceBindings(index, types);
        return finish(rows, delta, n, threads);
    }

    bool finish(const View &rows, const Delta &delta, size_t n, size_t threads) {
        const auto &types = *rows.runs;
        for (const auto &term : terms)
            cycles += term.core != 0 && !term.open;
        if (std::any_of(terms.begin(), terms.end(), [](const Tree &t) { return t.core != 0; })) {
            if (projection && std::any_of(terms.begin(), terms.end(), [](const Tree &t) {
                    return t.core && t.path[0] == limit;
                }))
                return false;
            if (terms.size() * bindings.size() > 640)
                return false;
            if (!prepareCores(rows, delta, n, threads))
                return false;
        }
        // Empty core support makes a whole term identically zero.
        // Remove it before estimating occupancy or charging worker jobs.
        std::erase_if(terms, [](const Tree &tree) { return tree.empty(); });
        if (terms.empty()) {
            workers = 1;
            return true;
        }
        for (auto &term : terms) {
            if (term.folded && term.nodes[term.anchor].parent != limit) {
                term.core = 0; // the marginal is now an ordinary child weight
                ++rerooted;
            }
            lifted += term.lifted();
        }
        prepareLeaves(rows, threads);
        size_t memory = 0, work = 0;
        std::vector<size_t> privateBytes;
        for (auto &term : terms) {
            folded += term.folded != 0;
            open += term.open;
            sparse += term.sparse != nullptr;
            size_t bytes = term.pairs ? term.ways * sizeof(Wide) * term.pairs->keys.size() : 0;
            if (term.triple) {
                ++projected;
                const auto &t = *term.triple;
                bytes += t.bytes(columns[term.nodes[t.c].column].vertices.size());
            }
            if (term.sparse)
                bytes += term.sparse->tuples.size();
            if (term.lifted())
                bytes += sizeof(Wide) * columns[term.nodes[term.anchor].column].vertices.size();
            if (term.pivotSide != limit)
                bytes += sizeof(uint) * (term.pairs->keys.size() + 2 * term.incidences);
            if (term.pairs) {
                size_t hubs = term.pairs->cached[0] + term.pairs->cached[1];
                cached += hubs;
                bytes += sizeof(Wide) * hubs;
            }
            for (uint i = 0; i < term.size; ++i) {
                auto &node = term.nodes[i];
                if (term.folded & (1u << i))
                    continue;
                size_t size = columns[node.column].vertices.size();
                work += size;
                if (node.required)
                    bytes += size * sizeof(uint);
                for (uint m = node.children; m; m &= m - 1) {
                    const auto &child = term.nodes[std::countr_zero(m)];
                    if (child.leaf == UINT32_MAX)
                        bytes += size * sizeof(Wide);
                    else if (types.changing & (1u << child.up))
                        bytes += size * sizeof(uint);
                }
            }
            privateBytes.push_back(bytes);
            memory = std::max(memory, bytes);
        }
        const size_t common = (delta.sparse ? 2 * n + 1 : rows.vertices) * sizeof(uint) + n * sizeof(Wide);
        memory += common;
        const size_t tasks = terms.size() * bindings.size();
        const size_t capacity = std::min(threads, (size_t{2} << 30) / memory);
        if (!capacity || (work + n * terms.size()) * bindings.size() >= 64000000 * std::min(tasks, capacity))
            return false;
        // Split within a binding when the team would be underfilled.
        // A large mutable child can dominate even a fully occupied wave:
        // give these terms extra slices, dispatching the longest first.
        const size_t bands = delta.seeds.size() + 1;
        const size_t minimum = projection || rows.vertices <= 65536 ? 8192 : 131072;
        std::vector<Estimate> estimates;
        for (auto &tree : terms)
            estimates.push_back(estimate(tree, rows, delta, n));
        for (size_t task = 0; task < tasks; ++task) {
            const auto &tree = terms[task % terms.size()];
            const auto &prediction = estimates[task % terms.size()];
            const size_t width = prediction.width;
            size_t target = capacity / tasks;
            if (!tree.core && prediction.scattered(n) && tasks <= capacity * 3)
                target = std::max(target, capacity / 6);
            if (width > 128 && tasks <= capacity * 2)
                target = std::max(target, capacity / 8);
            if (target > 1 && width >= 16)
                target = std::bit_ceil(target);
            size_t parts = std::clamp<size_t>(std::min(target, n / minimum), 1, bands);
            // A cyclic slice restores the entire path table. Extra
            // slices of short streams often cost more than the replay.
            if (blocks && tree.core && !tree.lifted() && parts > 1)
                parts = std::min(parts, std::max<size_t>(1, n / 393216));
            if (!tree.core && parts > 1)
                parts = prediction.slices(parts, n, std::min(capacity, tasks));
            partitions = std::max(partitions, parts);
            const size_t cost = prediction.restore + prediction.replay / parts;
            for (size_t s = 0; s < parts; ++s)
                schedule.push_back({task, s, parts, cost});
        }
        std::stable_sort(schedule.begin(), schedule.end(),
                         [](const Job &a, const Job &b) { return a.cost > b.cost; });
        workers = std::min(capacity, schedule.size());
        if ((projected || blocks) && workers < std::min(threads, schedule.size())) {
            // Jobs are claimed at most once. Even a worst-case overlap
            // of k jobs needs no more than the k largest states, one
            // head array and partial-count vector per worker. Count
            // each slice and each binding separately in this bound.
            std::vector<size_t> bytes;
            for (const auto &job : schedule)
                bytes.push_back(common + privateBytes[job.task % terms.size()]);
            std::sort(bytes.rbegin(), bytes.rend());
            size_t left = size_t{2} << 30;
            workers = 0;
            for (size_t charge : bytes) {
                if (charge > left || workers == threads)
                    break;
                ++workers;
                left -= charge;
            }
        }
        return true;
    }

#include "quotient_state.inl"

    template<class Count, class Done>
    size_t run(const Rows &input, const Delta &delta, size_t n, size_t band, size_t cap,
               std::atomic_bool &stop, Count *counts, std::vector<size_t> &jobs, Done done) const {
        const View rows(input, projection.get());
        if (terms.empty()) {
            std::fill_n(counts, n, 0);
            jobs[0] = n;
            done(0);
            return n;
        }
        std::vector<std::vector<Wide>> partial(workers);
        size_t tasks = terms.size() * bindings.size();
        const size_t bands = delta.seeds.size() + 1;
#pragma omp parallel num_threads(workers)
        {
            size_t tid = omp_get_thread_num();
            auto &acc = partial[tid];
            acc.resize(n);
#pragma omp for schedule(dynamic, 1) nowait
            for (size_t work = 0; work < schedule.size(); ++work) {
                const auto [task, slice, parts, cost] = schedule[work];
                size_t part = slice * bands / parts;
                size_t first = part * band;
                size_t end = std::min(n, (slice + 1) * bands / parts * band);
                if (stop)
                    continue;
                const auto &tree = terms[task % terms.size()];
                State state(*this, tree, rows, delta, bindings[task / terms.size()]);
                state.initialize(part, n);
                Wide last = state.total();
                for (size_t j = first; j < end && !stop; ++j) {
                    if (state.advance(j)) {
                        Wide next = state.total();
                        acc[j] += tree.sign * (next - last);
                        last = next;
                    }
                }
                // Apportion each stream position to exactly one task
                // for telemetry even if slice boundaries differ.
                auto share = [&](size_t n) { return n / tasks + (task < n % tasks); };
                jobs[tid] += share(end) - share(first);
            }
            done(tid);
        }
        if (stop)
            return 0;
#pragma omp parallel for num_threads(workers) schedule(static)
        for (size_t j = 0; j < n; ++j) {
            Wide v = 0;
            for (const auto &a : partial)
                if (!a.empty())
                    v += a[j];
            counts[j] = std::min<Wide>(cap == SIZE_MAX ? Wide(~Count{0}) : cap, v);
        }
        return n;
    }
};

} // namespace paracosm::safe_update
