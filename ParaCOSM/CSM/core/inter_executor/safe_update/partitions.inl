// Included inside Quotient.
// A loop or two different types on one edge makes a term zero.
// Choose a high-degree root in each component, keeping propagation
// towards the roots on narrow rows. Store the reverse traversal.
bool orient(const EdgeRuns &types, Tree tree) {
    auto &adjacent = tree.adjacent;
    uint width[limit]{};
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
    if (!orientCycle(tree, adjacent))
        return false;
    uint pending = ((1u << tree.size) - 1) ^ tree.core, end = 0;
    for (uint m = tree.core; m; m &= m - 1)
        tree.order[end++] = std::countr_zero(m);
    uint begin = 0;
    while (pending || begin < end) {
        if (begin == end) {
            auto score = [&](uint v) {
                bool internal = tree.nodes[v].required || std::popcount(adjacent[v]) > 1;
                return std::pair{internal, width[v]};
            };
            uint root = std::countr_zero(pending);
            for (uint m = pending; m; m &= m - 1) {
                uint i = std::countr_zero(m);
                if (score(i) > score(root))
                    root = i;
            }
            tree.roots |= 1u << root;
            tree.order[end++] = root;
            pending ^= 1u << root;
        }
        while (begin < end) {
            uint i = tree.order[begin++];
            auto &node = tree.nodes[i];
            for (uint m = adjacent[i]; m; m &= m - 1) {
                uint j = std::countr_zero(m);
                if (j == node.parent || ((tree.core >> i) & (tree.core >> j) & 1u))
                    continue;
                if (!(pending & (1u << j)))
                    return false;
                auto &child = tree.nodes[j];
                child.parent = i;
                child.up = node.slot[std::countr_zero(child.roles)];
                node.children |= 1u << j;
                tree.order[end++] = j;
                pending ^= 1u << j;
            }
        }
    }
    std::reverse(tree.order, tree.order + end);
    // Large child rows can only cause repeated fan-out if a
    // subtree or gate changes the child's weight during replay.
    for (uint i = 0; i < tree.size; ++i) {
        const auto &node = tree.nodes[i];
        if (node.parent != limit && tree.changing(i) && columns[node.column].maximum[node.up] > 4096)
            return false;
    }
    // Leaf messages need the new link only at insertion. A future
    // propagation can reread an old row only on the other slots.
    for (uint i = 0; i < tree.size; ++i) {
        const auto &node = tree.nodes[i];
        if (node.parent != limit && tree.changing(i))
            tree.replay |= 1u << node.up;
        if (tree.core & (1u << i))
            for (uint m = adjacent[i] & tree.core; m; m &= m - 1)
                tree.replay |= 1u << tree.edge(i, std::countr_zero(m));
    }
    tree.replay &= types.changing;
    terms.push_back(tree);
    return terms.size() <= maxTerms;
}

// True twins can be exchanged without changing any edge, gate or
// candidate set. Equality partitions with the same multiset of
// blocks of twin classes therefore have identical contributions.
// Keep the full sum of their Möbius coefficients.
struct Classes {
    using Key = std::array<uint64_t, limit>;
    std::map<Key, size_t> seen;
    uint64_t code[32]{};
    bool twins = false;

    Classes(const EdgeRuns &types, const std::array<Column, 32> &cols, uint free) {
        uint distinct = 0;
        for (uint m = free; m; m &= m - 1) {
            uint i = std::countr_zero(m);
            for (uint a = free ^ m; a; a &= a - 1) {
                uint j = std::countr_zero(a);
                const auto &x = types.roles[i], &y = types.roles[j];
                if (x.adjacent == y.adjacent && x.slot == y.slot &&
                    cols[i].vertices == cols[j].vertices) {
                    code[i] = code[j];
                    twins = true;
                    break;
                }
            }
            // At most ten roles. A four-bit count per class never carries.
            if (!code[i])
                code[i] = uint64_t{1} << (4 * distinct++);
        }
    }
    Key key(const Tree &tree) const {
        Key k{};
        for (uint i = 0; i < tree.size; ++i)
            for (uint m = tree.nodes[i].roles; m; m &= m - 1)
                k[i] += code[std::countr_zero(m)];
        std::sort(k.begin(), k.end());
        return k;
    }
};

bool enumerate(const EdgeRuns &types, Tree &tree, uint pending, Classes &classes) {
    if (!pending) {
        if (!classes.twins)
            return orient(types, tree);
        auto [entry, fresh] = classes.seen.emplace(classes.key(tree), terms.size());
        if (!fresh) {
            if (entry->second != SIZE_MAX)
                terms[entry->second].sign += tree.sign;
            return true;
        }
        if (!orient(types, tree))
            return false;
        // orient also succeeds when an inconsistent term vanishes.
        if (entry->second == terms.size())
            entry->second = SIZE_MAX;
        return true;
    }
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
        if (!enumerate(types, tree, pending ^ bit, classes))
            return false;
        tree.sign = sign;
        block ^= bit;
        tree.size -= fresh;
    }
    return true;
}
