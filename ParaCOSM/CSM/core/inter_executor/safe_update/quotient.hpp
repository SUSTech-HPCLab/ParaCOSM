#pragma once

#include "separator.hpp"

namespace paracosm::safe_update {

// After fixing a small separator, quotient the remaining pattern by
// possible equalities of data vertices. When every nonzero quotient is
// a forest, maintain one product of tree counts per inclusion-exclusion
// term. Larger/cyclic cases are left to the ordinary anchored search.
struct Quotient : SmallBindings {
    static constexpr uint limit = 9, maxTerms = 32;
    struct Node {
        uint roles = 0, column = 0, parent = limit, children = 0, required = 0;
        uint8_t slot[32]{}, up = 0;
    };
    struct Tree {
        Node nodes[limit];
        uint order[limit], size = 0, roots = 0;
        int sign = 1;
    };
    struct Column {
        std::vector<uint> vertices, id;
        uint maximum[17]{};
    };
    std::array<Column, 32> columns;
    std::vector<Tree> terms;
    size_t workers = 0;

    // A loop or two different types on one edge makes a term zero.
    // Choose a high-degree root in each component, keeping propagation
    // towards the roots on narrow rows. Store the reverse traversal.
    bool orient(const EdgeRuns &types, Tree tree) {
        uint adjacent[limit]{}, width[limit]{};
        for (uint i = 0; i < tree.size; ++i) {
            auto &node = tree.nodes[i];
            node.column = std::countr_zero(node.roles);
            for (uint m = node.roles; m; m &= m - 1) {
                uint r = std::countr_zero(m);
                if (columns[r].vertices.size() < columns[node.column].vertices.size())
                    node.column = r;
                const auto &role = types.roles[r];
                if (role.adjacent & node.roles)
                    return true;
                node.required |= role.adjacent & fixed;
                for (uint a = role.adjacent; a; a &= a - 1) {
                    uint j = std::countr_zero(a);
                    uint slot = role.slot[j];
                    width[i] = std::max(width[i], columns[r].maximum[slot]);
                    if (fixed & (1u << j)) {
                        if (node.slot[j] && node.slot[j] != slot)
                            return true;
                        node.slot[j] = slot;
                    } else {
                        for (uint k = 0; k < tree.size; ++k) {
                            auto &neighbor = tree.nodes[k];
                            if (!(neighbor.roles & (1u << j)))
                                continue;
                            adjacent[i] |= 1u << k;
                            uint key = std::countr_zero(neighbor.roles);
                            if (node.slot[key] && node.slot[key] != slot)
                                return true;
                            node.slot[key] = slot;
                        }
                    }
                }
            }
        }
        uint pending = (1u << tree.size) - 1, end = 0;
        while (pending) {
            uint root = std::countr_zero(pending);
            for (uint m = pending; m; m &= m - 1) {
                uint i = std::countr_zero(m);
                if (width[i] > width[root])
                    root = i;
            }
            tree.roots |= 1u << root;
            uint begin = end;
            tree.order[end++] = root;
            pending ^= 1u << root;
            while (begin < end) {
                uint i = tree.order[begin++];
                auto &node = tree.nodes[i];
                for (uint m = adjacent[i]; m; m &= m - 1) {
                    uint j = std::countr_zero(m);
                    if (j == node.parent)
                        continue;
                    if (!(pending & (1u << j)))
                        return false;
                    auto &child = tree.nodes[j];
                    child.parent = i;
                    child.up = node.slot[std::countr_zero(child.roles)];
                    if (columns[child.column].maximum[child.up] > 128)
                        return false;
                    node.children |= 1u << j;
                    tree.order[end++] = j;
                    pending ^= 1u << j;
                }
            }
        }
        std::reverse(tree.order, tree.order + end);
        terms.push_back(tree);
        return terms.size() <= maxTerms;
    }

    bool enumerate(const EdgeRuns &types, Tree &tree, uint pending) {
        if (!pending)
            return orient(types, tree);
        uint i = std::countr_zero(pending), bit = 1u << i;
        for (uint j = 0; j <= tree.size; ++j) {
            auto &block = tree.nodes[j].roles;
            if ((block & ~types.conflict[i]) || (block & types.roles[i].adjacent))
                continue;
            const int sign = tree.sign;
            const bool fresh = !block;
            if (fresh)
                ++tree.size;
            else
                tree.sign *= -std::popcount(block);
            block |= bit;
            if (!enumerate(types, tree, pending ^ bit))
                return false;
            tree.sign = sign;
            block ^= bit;
            tree.size -= fresh;
        }
        return true;
    }

    bool prepare(const Intersections &index, const Rows &rows, const Delta &delta, size_t n,
                 size_t threads, uint64_t visits) {
        if (n < 8192 || n > (1u << 22) || rows.vertices > (1u << 23) ||
            !collect(index, *rows.runs) || visits < 16 * bindings.size() * (rows.vertices + n))
            return false;
        const auto &types = *rows.runs;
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
        // Materialize the column ids only once. Each table row in the
        // incremental state is indexed by the narrowest constituent.
#pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (int i = 0; i < 32; ++i) {
            if (!(free & (1u << i)))
                continue;
            auto &col = columns[i];
            col.id.resize(rows.vertices);
            for (uint v = 0; v < rows.vertices; ++v) {
                if (!(rows.masks[v] & (1u << i)))
                    continue;
                col.id[v] = col.vertices.size();
                col.vertices.push_back(v);
                uint extra[17]{};
                for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next)
                    ++extra[types.code(0, 0, delta.links[p].edge)];
                for (uint c = 1; c <= types.maxWidth; ++c)
                    col.maximum[c] = std::max<uint>(col.maximum[c], rows.neighbors(v, c).size() + extra[c]);
            }
        }
        Tree tree;
        if (!enumerate(types, tree, free) || terms.empty())
            return false;
        // The final term (no identifications) bounds the number
        // of distinct matches. Arithmetic in the quotient is modulo
        // 2^128 and only the final, nonnegative delta is saturated.
        const auto &full = terms.back();
        Wide bound = bindings.size();
        for (uint i = 0; i < full.size; ++i) {
            const auto &node = full.nodes[i];
            size_t choices = columns[node.column].vertices.size();
            if (node.parent != limit)
                choices = std::min<size_t>(choices, columns[full.nodes[node.parent].column].maximum[node.up]);
            if (__builtin_mul_overflow(bound, Wide(choices), &bound))
                return false;
        }
        size_t memory = 0, work = 0;
        for (auto &term : terms) {
            size_t bytes = 0;
            for (uint i = 0; i < term.size; ++i) {
                auto &node = term.nodes[i];
                size_t size = columns[node.column].vertices.size();
                work += size;
                bytes += size * (sizeof(Wide) * std::popcount(node.children) + sizeof(uint));
            }
            memory = std::max(memory, bytes);
        }
        memory += rows.vertices * sizeof(uint) + n * sizeof(Wide);
        workers = std::min({threads, terms.size() * bindings.size(), (size_t{2} << 30) / memory});
        return workers && (work + n * terms.size()) * bindings.size() < 40000000 * workers;
    }

    struct State {
        const Quotient &plan;
        const Tree &tree;
        const Rows &rows;
        const Delta &delta;
        const Binding &fixedValues;

        // sum[i][u] counts all child-i completions at parent vertex u.
        std::vector<Wide> sum[limit];
        std::vector<uint> missing[limit], head;
        Wide roots[limit]{};
        uint gates[17]{}, links[17]{};

        State(const Quotient &plan, const Tree &tree, const Rows &rows, const Delta &delta,
              const Binding &values)
            : plan(plan), tree(tree), rows(rows), delta(delta), fixedValues(values),
              head(rows.vertices, Delta::none) {}

        uint key(uint i, uint x) const {
            return plan.columns[tree.nodes[i].column].id[x];
        }
        bool valid(uint i, uint x) const {
            const auto roles = tree.nodes[i].roles;
            return (rows.masks[x] & roles) == roles;
        }
        Wide product(uint i, uint k, uint exclude = limit) const {
            if (tree.nodes[i].required && missing[i][k])
                return 0;
            Wide value = 1;
            for (uint m = tree.nodes[i].children & ~(1u << exclude); m; m &= m - 1)
                value *= sum[std::countr_zero(m)][k];
            return value;
        }

        // All ancestors still see the old adjacency. If two nodes can
        // use the new edge, the upper occurrence is handled afterwards
        // in postorder with the updated child count.
        void increase(uint i, uint y, Wide value) {
            uint p = tree.nodes[i].parent;
            if (!valid(p, y))
                return;
            uint k = key(p, y);
            sum[i][k] += value;
            propagate(p, y, value * product(p, k, i));
        }
        void propagate(uint i, uint x, Wide change) {
            if (!change)
                return;
            const auto &node = tree.nodes[i];
            if (node.parent == limit) {
                roots[i] += change;
                return;
            }
            for (uint y : rows.neighbors(x, node.up))
                increase(i, y, change);
            for (uint p = head[x]; p != Delta::none; p = delta.links[p].next)
                if (delta.links[p].edge == rows.runs->edge[node.up])
                    increase(i, delta.links[p].to, change);
        }
        Wide total() const {
            Wide result = 1;
            for (uint m = tree.roots; m; m &= m - 1)
                result *= roots[std::countr_zero(m)];
            return result;
        }
        void initialize() {
            // Each child pushes its base counts to its parent. No
            // recursion is needed until all base products are complete.
            for (uint j = 0; j < tree.size; ++j) {
                uint i = tree.order[j];
                const auto &node = tree.nodes[i];
                const auto &vertices = plan.columns[node.column].vertices;
                if (node.parent != limit) {
                    links[node.up] |= 1u << j;
                    sum[i].resize(plan.columns[tree.nodes[node.parent].column].vertices.size());
                }
                if (node.required) {
                    missing[i].resize(vertices.size());
                    for (uint m = node.required; m; m &= m - 1)
                        gates[node.slot[std::countr_zero(m)]] |= 1u << j;
                }
                for (uint k = 0; k < vertices.size(); ++k) {
                    uint x = vertices[k];
                    if (!valid(i, x))
                        continue;
                    if (node.required) {
                        uint mask = node.required;
                        for (uint m = node.required; m; m &= m - 1) {
                            uint r = std::countr_zero(m);
                            auto list = rows.neighbors(x, node.slot[r]);
                            if (std::binary_search(list.begin(), list.end(), fixedValues[r]))
                                mask ^= 1u << r;
                        }
                        missing[i][k] = mask;
                    }
                    Wide value = product(i, k);
                    if (!value)
                        continue;
                    if (node.parent == limit)
                        roots[i] += value;
                    else
                        for (uint y : rows.neighbors(x, node.up))
                            if (valid(node.parent, y))
                                sum[i][key(node.parent, y)] += value;
                }
            }
        }

        bool advance(size_t j) {
            auto *pair = delta.links.get() + 2 * j;
            uint x = pair[1].to, y = pair[0].to;
            uint slot = rows.runs->code(0, 0, pair[0].edge);
            if ((rows.masks[x] | rows.masks[y]) & plan.fixed) {
                if (rows.masks[x] & plan.fixed)
                    std::swap(x, y);
                bool touched = false;
                for (uint m = gates[slot]; m; m &= m - 1) {
                    uint i = tree.order[std::countr_zero(m)];
                    if (!valid(i, x))
                        continue;
                    uint k = key(i, x);
                    uint &mask = missing[i][k];
                    for (uint a = mask & rows.masks[y]; a; a &= a - 1) {
                        uint r = std::countr_zero(a);
                        if (tree.nodes[i].slot[r] == slot && y == fixedValues[r]) {
                            mask ^= 1u << r;
                            if (!mask) {
                                propagate(i, x, product(i, k));
                                touched = true;
                            }
                        }
                    }
                }
                return touched;
            }
            for (uint m = links[slot]; m; m &= m - 1) {
                uint i = tree.order[std::countr_zero(m)];
                if (valid(i, x))
                    increase(i, y, product(i, key(i, x)));
                if (valid(i, y))
                    increase(i, x, product(i, key(i, y)));
            }
            head[x] = 2 * j;
            head[y] = 2 * j + 1;
            return links[slot];
        }
    };

    template<class Done>
    size_t run(const Rows &rows, const Delta &delta, size_t n, size_t cap,
               std::atomic_bool &stop, size_t *counts, std::vector<size_t> &jobs, Done done) const {
        std::vector<std::vector<Wide>> partial(workers);
        size_t tasks = terms.size() * bindings.size();
#pragma omp parallel num_threads(workers)
        {
            size_t tid = omp_get_thread_num();
            auto &acc = partial[tid];
            acc.resize(n);
#pragma omp for schedule(dynamic, 1) nowait
            for (size_t task = 0; task < tasks; ++task) {
                if (stop)
                    continue;
                const auto &tree = terms[task % terms.size()];
                State state(*this, tree, rows, delta, bindings[task / terms.size()]);
                state.initialize();
                Wide last = state.total();
                for (size_t j = 0; j < n && !stop; ++j) {
                    if (state.advance(j)) {
                        Wide next = state.total();
                        acc[j] += tree.sign * (next - last);
                        last = next;
                    }
                }
                jobs[tid] += n / tasks + (task < n % tasks);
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
            counts[j] = std::min<Wide>(cap, v);
        }
        return n;
    }
};

} // namespace paracosm::safe_update
