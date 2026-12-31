// Included inside Quotient.
// Estimate updates to a single row by propagating upper bounds from
// its children. A conjunction of gates can open just once. A very wide
// row is safe to scan on a one-shot change, but not on every insertion
// at another hub. These bounds decide cost only.
bool propagation(const EdgeRuns &types, Tree &tree) const {
    tree.live = tree.replay = 0;
    uint changes[limit]{};
    bool feasible = true;
    for (uint j = 0; j < tree.size; ++j) {
        uint i = tree.order[j];
        const auto &node = tree.nodes[i];
        const auto &col = columns[node.column];
        for (uint m = node.required; m; m &= m - 1)
            if (types.changing & (1u << node.slot[std::countr_zero(m)]))
                changes[i] = 1;
        for (uint m = node.children; m; m &= m - 1) {
            uint child = std::countr_zero(m), slot = tree.nodes[child].up;
            size_t perEdge = changes[child] + ((types.changing >> slot) & 1u);
            changes[i] = std::min<size_t>(1u << 24, changes[i] + perEdge * col.maximum[slot]);
        }
        if (tree.lifted() && i == tree.anchor)
            changes[i] = 1u << 24; // repeated changes from the core
        if (changes[i]) {
            tree.live |= 1u << i;
            if (node.parent != limit) {
                tree.replay |= 1u << node.up;
                size_t width = col.maximum[node.up];
                if (width > 4096 && width * changes[i] > (1u << 25))
                    feasible = false;
            }
        }
        if (tree.core & (1u << i))
            for (uint m = tree.adjacent[i] & tree.core; m; m &= m - 1)
                tree.replay |= 1u << tree.edge(i, std::countr_zero(m));
    }
    tree.replay &= types.changing;
    return feasible;
}

// Reverse one attachment path, then recover postorder. The static
// triangle and its folded descendants keep their original orientation.
bool reroot(const EdgeRuns &types, Tree &tree, uint target = limit) const {
    for (uint root = 0; root < tree.size; ++root) {
        if (target != limit && root != target)
            continue;
        uint ancestor = root;
        while (tree.nodes[ancestor].parent != limit)
            ancestor = tree.nodes[ancestor].parent;
        if (root == ancestor || (tree.folded && ancestor != tree.anchor))
            continue;
        Tree candidate = tree;
        if (!tree.folded && ancestor != tree.path[0] && ancestor != tree.path[1]) {
            // A pivot can also separate two changing regions. Bound
            // the full projected incidence before admitting this plan.
            if (!(tree.core & (1u << ancestor)) || tree.path[0] == limit)
                continue;
            for (uint s = 0; s < tree.ways; ++s)
                if (tree.path[2+s] == ancestor)
                    candidate.pivotSide = s;
            if (candidate.pivotSide == limit)
                continue;
        }
        candidate.anchor = ancestor;
        candidate.roots |= 1u << root;
        uint child = limit;
        uint8_t slot = 0;
        for (uint i = root; i != limit;) {
            auto &node = candidate.nodes[i];
            uint parent = node.parent;
            if (child != limit)
                node.children &= ~(1u << child);
            if (parent != limit)
                node.children |= 1u << parent;
            node.parent = child;
            child = i;
            std::swap(slot, node.up);
            i = parent;
        }
        uint done = 0, end = 0;
        while (end < tree.size) {
            const uint before = end;
            for (uint i = 0; i < tree.size; ++i) {
                // Build the core marginal before sending it through
                // the reversed path. Every other core role must be ready.
                uint need = candidate.nodes[i].children;
                if (i == ancestor && candidate.lifted())
                    need |= candidate.core ^ (1u << ancestor);
                if (!(done & (1u << i)) && !(need & ~done)) {
                    candidate.order[end++] = i;
                    done |= 1u << i;
                }
            }
            if (before == end)
                return false;
        }
        if (propagation(types, candidate)) {
            tree = std::move(candidate);
            return true;
        }
    }
    return false;
}

// A loop or two different types on one edge makes a term zero.
// Choose a high-degree root in each component, keeping propagation
// towards the roots on narrow rows. Store the reverse traversal.
bool orient(const EdgeRuns &types, Tree tree, Tree *result = nullptr) {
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
    if (raw) {
        // Distinct neighbors in one slot cannot exceed its maximum
        // degree on the union graph. If only one merge is possible,
        // that equality holds in every prefix. Retain the coefficient
        // and let isomorphic terms cancel later.
        // Leave the original (unmerged) pattern intact for fits().
        for (uint i = 0; i < tree.size && tree.size < uint(std::popcount(types.all)); ++i) {
            const auto &col = columns[tree.nodes[i].column];
            uint group[17]{};
            for (uint m = adjacent[i]; m; m &= m-1) {
                uint j = std::countr_zero(m), slot = tree.edge(i,j);
                group[slot] |= 1u << j;
                if (std::popcount(group[slot]) <= int(col.maximum[slot]))
                    continue;
                uint left = limit, right = limit, options = 0;
                for (uint x = group[slot]; x; x &= x-1) {
                    uint v = std::countr_zero(x);
                    for (uint y = (x & (x-1)) & ~adjacent[v]; y; y &= y-1) {
                        left = v;
                        right = std::countr_zero(y);
                        ++options;
                    }
                }
                if (!options)
                    return true;
                if (options > 1)
                    continue;
                Tree next;
                next.sign = tree.sign;
                for (uint x = 0; x < tree.size; ++x)
                    if (x != right)
                        next.nodes[next.size++].roles = tree.nodes[x].roles;
                next.nodes[left].roles |= tree.nodes[right].roles;
                return orient(types, std::move(next));
            }
        }
        terms.push_back(std::move(tree));
        return terms.size() <= maxTerms;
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
                // On grouped graphs long arms multiply the cost of
                // propagation. Minimize the maximum distance to a leaf,
                // keeping the wider hub at the root in a tie.
                unsigned height = 0;
                if (projection) {
                    uint seen = 0, fringe = 1u << v;
                    while (fringe) {
                        seen |= fringe;
                        uint next = 0;
                        for (uint m = fringe; m; m &= m - 1)
                            next |= adjacent[std::countr_zero(m)];
                        fringe = next & ~seen;
                        ++height;
                    }
                }
                return std::tuple{internal, limit - height, width[v]};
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
    if (!propagation(types, tree)) {
        // Turn a static triangle or an endpoint marginal into a
        // vertex weight and move the root towards the busy hub.
        if (!tree.core || tree.open || tree.path[0] == limit)
            return false;
        markFolded(tree, types);
        if (!reroot(types, tree))
            return false;
    }
    if (result) {
        *result = std::move(tree);
        return true;
    }
    terms.push_back(tree);
    return terms.size() <= maxTerms;
}

// Fixed roles with identical slots, neighbours and candidate domains
// impose the same conjunction under any permutation of their values.
// Evaluate the ascending representative and retain its full multiplicity.
void reduceBindings(const Intersections &index, const EdgeRuns &types) {
    const size_t original = bindings.size();
    if (original < 2)
        return;
    for (uint m = fixed; m; m &= m - 1) {
        uint i = std::countr_zero(m);
        const auto &u = types.roles[i];
        for (uint a = m & (m - 1); a; a &= a - 1) {
            uint j = std::countr_zero(a);
            const auto &v = types.roles[j];
            if (u.adjacent == v.adjacent && u.slot == v.slot && index.domains[i] == index.domains[j])
                std::erase_if(bindings, [&](const Binding &b) { return b[i] > b[j]; });
        }
    }
    // Distinct values make every orbit the same size. The 128-bit
    // bound was checked on the original binding count.
    const int scale = original / bindings.size();
    for (auto &term : terms)
        term.sign *= scale;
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

// Equality partitions that are not related by an automorphism of the
// original pattern may still induce exactly the same labelled join. A
// column implies all roles in its common mask, so merged roles often
// reduce to a single column. Keep gates distinguished by fixed role id.
void mergeEquivalent(uint free) {
    uint representative[32]{};
    for (uint m = free; m; m &= m - 1) {
        const uint i = std::countr_zero(m);
        uint same = columns[i].common & free;
        while (same && columns[std::countr_zero(same)].vertices.size() != columns[i].vertices.size())
            same &= same - 1;
        representative[i] = same ? std::countr_zero(same) : i;
    }
    auto domain = [&](const Node &v) {
        if (!(v.roles & ~columns[v.column].common))
            return 1u << representative[v.column];
        return v.roles;
    };
    auto identical = [&](const Tree &a, const Tree &b) {
        if (a.size != b.size)
            return false;
        uint candidates[limit]{}, matched[limit]{};
        for (uint i = 0; i < a.size; ++i) {
            const auto &u = a.nodes[i];
            for (uint j = 0; j < b.size; ++j) {
                const auto &v = b.nodes[j];
                if (domain(u) != domain(v) || u.required != v.required ||
                    std::popcount(a.adjacent[i]) != std::popcount(b.adjacent[j]))
                    continue;
                uint gates = u.required;
                while (gates && u.slot[std::countr_zero(gates)] == v.slot[std::countr_zero(gates)])
                    gates &= gates - 1;
                if (!gates)
                    candidates[i] |= 1u << j;
            }
            if (!candidates[i])
                return false;
        }
        // A failed or interrupted isomorphism check just keeps both
        // terms. A hash or an incomplete mapping never justifies a merge.
        int budget = 256;
        auto match = [&](auto &&self, uint i, uint used) -> bool {
            if (i == a.size)
                return true;
            for (uint m = candidates[i] & ~used; m; m &= m - 1) {
                if (--budget < 0)
                    return false;
                uint j = std::countr_zero(m);
                uint k = 0;
                for (; k < i; ++k) {
                    const bool x = a.adjacent[i] & (1u << k);
                    const bool y = b.adjacent[j] & (1u << matched[k]);
                    if (x != y || (x && a.edge(i, k) != b.edge(j, matched[k])))
                        break;
                }
                if (k == i) {
                    matched[i] = j;
                    if (self(self, i + 1, used | (1u << j)))
                        return true;
                }
            }
            return false;
        };
        return match(match, 0, 0);
    };
    size_t keep = 0;
    for (size_t i = 0; i < terms.size(); ++i) {
        size_t j = 0;
        while (j < keep && !identical(terms[j], terms[i]))
            ++j;
        if (j < keep)
            terms[j].sign += terms[i].sign;
        else {
            if (i != keep)
                terms[keep] = std::move(terms[i]);
            ++keep;
        }
    }
    merged = terms.size() - keep;
    terms.resize(keep);
}
