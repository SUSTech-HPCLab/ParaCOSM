// Included inside Quotient.
// Peel hanging trees. Choose opposite endpoints that leave small
// typed rows on the interior(s) of the two paths.
bool orientCycle(Tree &tree, const uint *adjacent) const {
    uint core = (1u << tree.size) - 1;
    for (;;) {
        uint before = core;
        for (uint i = 0; i < tree.size; ++i)
            if (std::popcount(adjacent[i] & core) < 2)
                core &= ~(1u << i);
        if (before == core)
            break;
    }
    if (!core) {
        // A forest can contain two mutable hubs separated by one
        // narrow vertex. No rooting keeps both out of the upward
        // propagation path. Use the same two-endpoint join, with
        // a constant unconstrained second side.
        for (uint i = 0; i < tree.size; ++i) {
            uint hubs = 0;
            for (uint m = adjacent[i]; m; m &= m - 1) {
                const uint j = std::countr_zero(m);
                if (!tree.nodes[j].required && std::has_single_bit(adjacent[j]))
                    continue;
                uint slot = tree.edge(i, j);
                if (columns[tree.nodes[j].column].maximum[slot] > 1024 &&
                    columns[tree.nodes[i].column].maximum[slot] <= 128)
                    hubs |= 1u << j;
            }
            if (std::popcount(hubs) != 2)
                continue;
            tree.open = true;
            tree.core = hubs | (1u << i);
            tree.path[0] = std::countr_zero(hubs);
            tree.path[1] = std::countr_zero(hubs & (hubs - 1));
            tree.path[2] = i;
            break;
        }
        return true;
    }
    tree.core = core;
    // A book of triangles or a complete two-by-k bipartite
    // core also factorizes given the two common endpoints. A
    // direct closing edge contributes one additional factor.

    size_t best = SIZE_MAX;
    for (uint i = 0; i < tree.size; ++i) {
        if (!(core & (1u << i)))
            continue;
        uint ends = adjacent[i] & core;
        if (std::popcount(ends) != 2)
            continue;
        uint x = std::countr_zero(ends), y = std::countr_zero(ends & (ends - 1));
        size_t score = 0;
        for (uint m = core ^ ends; m; m &= m - 1) {
            uint j = std::countr_zero(m);
            if ((adjacent[j] & core) != ends) {
                score = SIZE_MAX;
                break;
            }
            const auto &c = columns[tree.nodes[j].column];
            size_t left = c.maximum[tree.edge(j, x)], right = c.maximum[tree.edge(j, y)];
            if (std::max(left, right) > 1024) {
                score = SIZE_MAX;
                break;
            }
            score += c.vertices.size() * left * right;
        }
        if (score < best) {
            best = score;
            tree.path[0] = x;
            tree.path[1] = y;
            tree.ways = 0;
            for (uint m = core ^ ends; m; m &= m - 1)
                tree.path[2 + tree.ways++] = std::countr_zero(m);
            if (adjacent[x] & (1u << y))
                tree.path[2 + tree.ways++] = limit;
        }
    }
    return true; // no narrow pivot also selects tuple lists
}

// Build the intersection of the two possible endpoint domains on
// the final graph. Traversal during matching still uses the exact
// prefix. Bound preprocessing even on highly skewed data.
template<class Emit>
bool possiblePairs(const Tree &tree, const View &rows, const Delta &delta,
                   uint pivot, Emit emit) const {
    uint a = tree.path[0], b = tree.path[1];
    size_t budget = 1u << 25;
    auto visit = [&](uint x, uint u, uint v, auto fn) {
        uint slot = tree.edge(u, v), mask = tree.nodes[v].roles;
        for (uint y : rows.neighbors(x, slot))
            if ((rows.masks[y] & mask) == mask && !fn(y))
                return false;
        for (uint j = delta.scratch[x]; j != Delta::none; j = delta.links[j].next) {
            const auto &e = delta.links[j];
            if (e.edge == rows.runs->edge[slot] && (rows.masks[e.to] & mask) == mask && !fn(e.to))
                return false;
        }
        return true;
    };
    uint u = pivot == limit ? a : pivot;
    const auto &node = tree.nodes[u];
    for (uint x : columns[node.column].vertices) {
        if ((rows.masks[x] & node.roles) != node.roles)
            continue;
        auto append = [&](uint l, uint r) { return budget-- && emit(l, r, x); };
        if (pivot == limit) {
            if (!visit(x, a, b, [&](uint r) { return append(x, r); }))
                return false;
        } else if (!visit(x, u, a, [&](uint l) {
            return visit(x, u, b, [&](uint r) { return append(l, r); });
        })) {
            return false;
        }
    }
    return true;
}

#include "static_triangle.inl"

// Estimate path volume on evenly spaced pivots. Only the choice
// of build side and the fallback decision use this estimate.
size_t pathVolume(const Tree &tree, uint pivot, const View &rows, const Delta &delta) const {
    const auto &vertices = columns[tree.nodes[pivot].column].vertices;
    size_t total = 0, count = 0;
    uint left = tree.edge(pivot, tree.path[0]), right = tree.edge(pivot, tree.path[1]);
    for (size_t i = 0; i < vertices.size(); i += (vertices.size() + 511) / 512) {
        ++count;
        uint v = vertices[i];
        uint roles = tree.nodes[pivot].roles;
        if ((rows.masks[v] & roles) != roles)
            continue;
        size_t a = rows.neighbors(v, left).size(), b = rows.neighbors(v, right).size();
        for (uint p = delta.scratch[v]; p != Delta::none; p = delta.links[p].next) {
            uint slot = rows.slot(v, delta.links[p].to, delta.links[p].edge);
            a += slot == left;
            b += slot == right;
        }
        total += a * b;
    }
    return count ? total * vertices.size() / count : 0;
}

bool buildPairs(Tree &tree, const View &rows, const Delta &delta) const {
    if (tree.folded)
        return foldTriangle(tree, rows, delta);
    if (tree.pivotSide != limit &&
        !possiblePairs(tree,rows,delta,tree.anchor,[&](uint,uint,uint) {
            return ++tree.incidences <= (1u << 22);
        }))
        return false;
    tree.pairs = std::make_shared<CyclePairs>();
    auto &pairs = *tree.pairs;
    const uint a = tree.path[0], b = tree.path[1];
    if (tree.open) {
        if (!possiblePairs(tree, rows, delta, tree.path[2],
                           [&](uint x, uint y, uint) { return pairs.insert(x, y); }))
            return false;
    } else if (tree.path[3] == limit && !(rows.runs->changing & (1u << tree.edge(a, b)))) {
        // The direct side of a triangle is immutable. A large edge
        // relation need not fit in a hash table: probe only endpoints
        // reached through the pivot, from the narrower side.
        const uint slot = tree.edge(a, b);
        bool swap = columns[tree.nodes[a].column].maximum[slot] >
                    columns[tree.nodes[b].column].maximum[slot];
        if (!possiblePairs(tree, rows, delta, tree.path[2], [&](uint x, uint y, uint) {
            auto row = rows.neighbors(swap ? y : x, slot);
            return !std::binary_search(row.begin(), row.end(), swap ? x : y) || pairs.insert(x, y);
        }))
            return false;
    } else {
        uint first = tree.path[3], second = tree.path[2];
        if (first != limit) {
            const size_t one = pathVolume(tree, first, rows, delta);
            const size_t two = pathVolume(tree, second, rows, delta);
            // Dense immutable paths have no update-side benefit
            // to offset a large build. With changing edges, many
            // paths may share a small hot set of endpoint pairs.
            auto changing = [&](uint pivot) {
                return tree.replay & ((1u << tree.edge(pivot, a)) | (1u << tree.edge(pivot, b)));
            };
            if (!fixed && !changing(first) && !changing(second) &&
                std::min(one, two) > 2 * CyclePairs::maxPairs)
                return false;
            if (two < one && one > CyclePairs::maxPairs)
                std::swap(first, second);
        }
        // An immutable chord also filters two-hop endpoint pairs.
        const uint chord = tree.edge(a, b);
        const bool close = chord && !(tree.replay & (1u << chord));
        if (!possiblePairs(tree, rows, delta, first, [&](uint x, uint y, uint) {
            if (close) {
                auto row = rows.neighbors(x, chord);
                if (!std::binary_search(row.begin(), row.end(), y))
                    return true;
            }
            return pairs.insert(x, y);
        }))
            return false;
        std::vector<uint8_t> both(pairs.keys.size());
        if (!possiblePairs(tree, rows, delta, second, [&](uint x, uint y, uint) {
            uint id = pairs.lookup(x, y);
            if (id != CyclePairs::absent)
                both[id] = 1;
            return true;
        }))
            return false;
        pairs.intersect(both);
    }
    for (uint end = 0; end < 2; ++end) {
        uint i = tree.path[end];
        if (tree.changing(i) && !tree.lifted()) {
            const auto &c = columns[tree.nodes[i].column];
            const uint j = tree.path[end ^ 1];
            // Changes arriving through a subtree can fan out again
            // here. Cache even short rows on the smaller endpoint
            // domain when the reverse incidence is correspondingly thin.
            const size_t other = columns[tree.nodes[j].column].vertices.size();
            const bool concentrate = tree.nodes[i].children &&
                                     (!tree.changing(j) || c.vertices.size() * 2 < other);
            pairs.classify(end, c.vertices.size(), c.id.get(), concentrate ? 2 : 16);
        }
    }
    for (uint end = 0; end < 2; ++end) {
        uint i = tree.path[end];
        if (tree.changing(i)) {
            const auto &c = columns[tree.nodes[i].column];
            const auto &other = columns[tree.nodes[tree.path[end ^ 1]].column];
            pairs.link(end, c.vertices.size(), c.id.get(), other.id.get());
        }
    }
    return true;
}

// Different equality partitions can have an identical cycle and
// differ only outside it. Role masks determine the edge slots and
// column ids. Reuse immutable support, never private prefix weights.
bool prepareCores(const View &rows, const Delta &delta, size_t n, size_t threads) {
    std::map<std::vector<uint>, size_t> first;
    std::vector<size_t> source(terms.size());
    std::vector<size_t> unique;
    for (size_t i = 0; i < terms.size(); ++i) {
        auto &term = terms[i];
        source[i] = i;
        if (!term.core)
            continue;
        if (term.path[0] != limit) {
            if (term.anchor == limit)
                markFolded(term, *rows.runs);
            std::vector<uint> key;
            if (term.folded) {
                key = {1, term.nodes[term.anchor].roles};
                for (uint m = term.folded; m; m &= m - 1)
                    key.push_back(term.nodes[std::countr_zero(m)].roles);
                std::sort(key.begin() + 2, key.end());
            } else {
                key = {0, term.open, term.ways, term.changing(term.path[0]), term.changing(term.path[1]),
                       term.lifted() ? term.nodes[term.anchor].roles : 0};
                for (uint p : term.path)
                    key.push_back(p == limit ? 0 : term.nodes[p].roles);
            }
            source[i] = first.emplace(std::move(key), i).first->second;
        } else {
            // Tuple paths and their incidence lists are indexed by node
            // number. Preserve positions and every index requirement.
            std::vector<uint> key{2, term.core};
            for (uint m = term.core; m; m &= m - 1) {
                uint j = std::countr_zero(m);
                key.push_back(term.nodes[j].roles);
                key.push_back(term.changing(j));
                key.push_back(term.nodes[j].required || term.nodes[j].children);
            }
            source[i] = first.emplace(std::move(key), i).first->second;
        }
        if (source[i] == i)
            unique.push_back(i);
    }
    // Bound the combined tuple arena and visits across distinct cores.
    size_t lists = 0;
    for (size_t i : unique)
        lists += terms[i].path[0] == limit;
    const size_t capacity = std::min(Core::maxTuples, (size_t{1} << 24) / std::max<size_t>(1, lists));
    size_t eligible = 0;
    for (size_t i : unique)
        if (terms[i].path[0] == limit && prepareTriple(terms[i],rows,delta,0))
            ++eligible;
    const size_t tripleCapacity = std::min(size_t{1} << 23, (size_t{1} << 24) / std::max<size_t>(1, eligible));
    const size_t budget = std::min({size_t{1} << 26, std::max(n * 128, size_t{1} << 22),
                                    (size_t{1} << 29) / std::max<size_t>(1, lists)});
    bool failed = false;
    const auto buildThreads = std::min<size_t>(threads, lists ? 16 : 8);
#pragma omp parallel for num_threads(buildThreads) schedule(dynamic) reduction(|| : failed)
    for (size_t j = 0; j < unique.size(); ++j) {
        auto &term = terms[unique[j]];
        if (term.path[0] == limit) {
            if (prepareTriple(term,rows,delta,tripleCapacity))
                continue;
            term.sparse = std::make_shared<Core>();
            if (!term.sparse->build(term, columns, rows, delta, budget, capacity))
                failed = true;
        } else if (!buildPairs(term, rows, delta)) {
            failed = true;
        }
    }
    if (failed)
        return false;
    for (size_t i = 0; i < terms.size(); ++i)
        if (source[i] != i) {
            ++shared;
            terms[i].triple = terms[source[i]].triple;
            terms[i].sparse = terms[source[i]].sparse;
            terms[i].pairs = terms[source[i]].pairs;
            terms[i].incidences = terms[source[i]].incidences;
            terms[i].marginal = terms[source[i]].marginal;
        }
    return true;
}
