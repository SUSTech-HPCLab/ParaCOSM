// Included inside Quotient.
struct State {
    const Quotient &plan;
    const Tree &tree;
    const Rows &rows;
    const Delta &delta;
    const Binding &fixedValues;

    // sum[i][u] counts all child-i completions at parent vertex u.
    std::vector<Wide> sum[limit];
    std::vector<uint> missing[limit], units[limit];
    const uint *unit[limit]{};
    std::unique_ptr<uint[]> head;
    Wide roots[limit]{}, cycleSum = 0;
    std::vector<Wide> mass;
    uint gates[17]{}, links[17]{};

    State(const Quotient &plan, const Tree &tree, const Rows &rows, const Delta &delta,
          const Binding &values)
        : plan(plan), tree(tree), rows(rows), delta(delta), fixedValues(values),
          head(new uint[rows.vertices]) {}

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
        for (uint m = tree.nodes[i].children & ~(1u << exclude); m; m &= m - 1) {
            uint child = std::countr_zero(m);
            value *= unit[child] ? unit[child][k] : sum[child][k];
        }
        return value;
    }

#include "cycle_mass.inl"

    // All ancestors still see the old adjacency. If two nodes can
    // use the new edge, the upper occurrence is handled afterwards
    // in postorder with the updated child count.
    void increase(uint i, uint y, Wide value) {
        uint p = tree.nodes[i].parent;
        if (!valid(p, y))
            return;
        uint k = key(p, y);
        if (unit[i])
            ++units[i][k];
        else
            sum[i][k] += value;
        propagate(p, y, value * product(p, k, i));
    }
    void propagate(uint i, uint x, Wide change) {
        if (!change)
            return;
        const auto &node = tree.nodes[i];
        if (node.parent == limit) {
            if (tree.core & (1u << i))
                cycleChange(i, x, change);
            else
                roots[i] += change;
            return;
        }
        for (uint y : rows.neighbors(x, node.up))
            increase(i, y, change);
        if (!(tree.replay & (1u << node.up)))
            return;
        for (uint p = head[x]; p != Delta::none; p = delta.links[p].next)
            if (delta.links[p].edge == rows.runs->edge[node.up])
                increase(i, delta.links[p].to, change);
    }
    Wide total() const {
        Wide result = tree.core ? cycleSum : Wide{1};
        for (uint m = tree.roots; m; m &= m - 1)
            result *= roots[std::countr_zero(m)];
        return result;
    }
    void initialize(size_t part) {
        if (part) {
            const auto *seed = delta.seeds[part - 1];
            if (delta.sparse) {
                for (size_t v = 0; v < rows.vertices; ++v)
                    head[v] = seed[delta.scratch[v] + 1u];
            } else {
                std::copy_n(seed, rows.vertices, head.get());
            }
        } else {
            std::fill_n(head.get(), rows.vertices, Delta::none);
        }
        // Each child pushes its base counts to its parent. No
        // recursion is needed until all base products are complete.
        for (uint j = 0; j < tree.size; ++j) {
            uint i = tree.order[j];
            if (tree.folded & (1u << i))
                continue;
            const auto &node = tree.nodes[i];
            const auto &vertices = plan.columns[node.column].vertices;
            if (node.parent != limit) {
                links[node.up] |= 1u << j;
                if (node.leaf == UINT32_MAX)
                    sum[i].resize(plan.columns[tree.nodes[node.parent].column].vertices.size());
            }
            if (node.leaf != UINT32_MAX) {
                const auto &base = plan.leaves[node.leaf].base;
                // Each simple-graph leaf contributes at most one
                // per neighbor, so a vertex-sized counter suffices.
                if (!(rows.runs->changing & (1u << node.up))) {
                    unit[i] = base.data();
                    continue;
                }
                units[i] = base;
                unit[i] = units[i].data();
                if (part) {
                    const auto &parents = plan.columns[tree.nodes[node.parent].column].vertices;
                    for (uint k = 0; k < parents.size(); ++k)
                        for (uint p = head[parents[k]]; p != Delta::none; p = delta.links[p].next) {
                            const auto &e = delta.links[p];
                            if (e.edge == rows.runs->edge[node.up] && valid(i, e.to))
                                ++units[i][k];
                        }
                }
                continue;
            }
            if (node.required) {
                // Walk each fixed neighbor once, not a binary search
                // in every candidate's adjacency for each gate.
                missing[i].assign(vertices.size(), node.required);
                for (uint m = node.required; m; m &= m - 1) {
                    uint r = std::countr_zero(m), slot = node.slot[r], v = fixedValues[r];
                    gates[slot] |= 1u << j;
                    auto accept = [&](uint x) {
                        if (valid(i, x))
                            missing[i][key(i, x)] &= ~(1u << r);
                    };
                    for (uint x : rows.neighbors(v, slot))
                        accept(x);
                    for (uint p = head[v]; p != Delta::none; p = delta.links[p].next)
                        if (delta.links[p].edge == rows.runs->edge[slot])
                            accept(delta.links[p].to);
                }
            }
            if (tree.core & (1u << i))
                continue;
            for (uint k = 0; k < vertices.size(); ++k) {
                uint x = vertices[k];
                if (!node.required && !valid(i, x))
                    continue;
                Wide value = product(i, k);
                if (!value)
                    continue;
                if (node.parent == limit)
                    roots[i] += value;
                else {
                    for (uint y : rows.neighbors(x, node.up))
                        if (valid(node.parent, y))
                            sum[i][key(node.parent, y)] += value;
                    for (uint p = part ? head[x] : Delta::none; p != Delta::none; p = delta.links[p].next) {
                        auto &e = delta.links[p];
                        if (e.edge == rows.runs->edge[node.up] && valid(node.parent, e.to))
                            sum[i][key(node.parent, e.to)] += value;
                    }
                }
            }
        }
        if (tree.core)
            initializeCycle();
    }

    bool advance(size_t j) {
        auto *pair = delta.links.get() + 2 * j;
        uint x = pair[1].to, y = pair[0].to;
        if (!rows.masks[x] || !rows.masks[y])
            return false;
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
        if (tree.core && !tree.folded && (tree.replay & (1u << slot))) {
            extendCycle(x, y, slot);
            extendCycle(y, x, slot);
        }
        if (tree.replay & (1u << slot)) {
            head[x] = 2 * j;
            head[y] = 2 * j + 1;
        }
        return tree.core || links[slot];
    }
};
