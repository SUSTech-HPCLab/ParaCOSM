// Included from probe.hpp
namespace paracosm::safe_update {

inline size_t Probe::product(const Forest &tree, uint components) {
    size_t result = 1;
    for (; components; components &= components - 1) {
        const uint i = std::countr_zero(components);
        const auto &n = tree.nodes[i];
        const uint u = path[n.parent];
        const auto list = rows.neighbors(u, n.slot);
        size_t count = 0;
        // An isolated leaf needs only its visible degree minus the exact
        // intersection with the forbidden prefix. The current insertion
        // has not been published and thus needs no special subtraction.
        if (n.arm != Forest::none && arms && arms->slots[u] != Forest::none) {
            count = sums[arms->slots[u] + n.arm];
        } else if (!n.children) {
            count = list.size();
            for (uint p = head[u]; p != none; p = links[p].next)
                count += links[p].edge == n.edge && links[p].label == n.label;
            if (count <= n.reserved)
                return 0;
            count -= n.reserved;
            for (uint m = n.conflicts; m && count; m &= m - 1) {
                const uint v = path[std::countr_zero(m)];
                if (u != v)
                    count -= has(u, v, n.edge, n.label);
            }
        } else {
            const auto keys = n.dependencies;
            uint x = 0, y = 0;
            size_t slot = memoSize;
            if (keys && std::popcount(keys) <= 2 && work >= 64) {
                x = path[std::countr_zero(keys)];
                y = path[std::bit_width(keys) - 1];
                slot = cacheSlot(x, y, i);
            }
            if (slot != memoSize && depths[slot] == i && memo[slot].a == x && memo[slot].b == y)
                count = memo[slot].count;
            else {
                work += list.size() + 1;
                auto add = [&](uint v) {
                    if (support && !(support[v] & n.role))
                        return;
                    for (uint m = n.conflicts; m; m &= m - 1)
                        if (path[std::countr_zero(m)] == v)
                            return;
                    path[i] = v;
                    count += std::min(cap - count, product(tree, n.children));
                };
                for (uint v : list) {
                    add(v);
                    if (count == cap)
                        break;
                }
                for (uint p = head[u]; p != none && count < cap; p = links[p].next)
                    if (links[p].edge == n.edge && links[p].label == n.label)
                        add(links[p].to);
                if (slot != memoSize) {
                    memo[slot] = {x, y, count};
                    depths[slot] = i;
                }
            }
        }
        if (!count)
            return 0;
        if (result == 1)
            result = std::min(count, cap);
        else if (count != 1) {
            size_t value;
            result = __builtin_mul_overflow(result, count, &value) ? cap : std::min(value, cap);
        }
    }
    return result;
}

inline void Probe::countTree(size_t index) {
    validSlots = 0;
    const auto &tree = forest[index];
    total += std::min(cap - total, product(tree, tree.roots));
}

} // namespace paracosm::safe_update
