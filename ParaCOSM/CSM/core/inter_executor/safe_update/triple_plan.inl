// Included in Quotient. A core may have several common neighbors
// of A,B,C plus independent paths between A and B. Eliminate each
// interior separately. The outer dictionary indexes (A,B), the inner
// one indexes ((A,B),C). Neither dictionary makes an edge visible.
bool prepareTriple(Tree &tree, const View &rows, const Delta &delta, size_t capacity) const {
    const uint core = tree.core;
    if (std::popcount(core) < 5 || projection)
        return false;
    auto fixedWeight = [&](uint i) { return !tree.nodes[i].required && !tree.nodes[i].children; };
    for (uint m = core; m; m &= m - 1) {
        uint pivot = std::countr_zero(m);
        uint ends = tree.adjacent[pivot] & core;
        if (std::popcount(ends) != 3)
            continue;
        for (uint k = ends; k; k &= k - 1) {
            uint c = std::countr_zero(k), pair = ends ^ (1u << c);
            uint a = std::countr_zero(pair), b = std::countr_zero(pair & (pair - 1));
            if (!fixedWeight(a) || !fixedWeight(b) || (tree.adjacent[c] & pair))
                continue;
            uint chord = tree.edge(a, b);
            if (chord && (rows.runs->changing & (1u << chord)))
                continue;
            uint inner = 0, outer = 0, left = 0, right = 0;
            for (uint j = core ^ ends; j; j &= j - 1) {
                const uint adj = tree.adjacent[std::countr_zero(j)] & core;
                if (adj == ends)
                    inner |= j & -j;
                else if (adj == pair)
                    outer |= j & -j;
                else if (adj == (ends ^ (1u << a)))
                    right |= j & -j;
                else if (adj == (ends ^ (1u << b)))
                    left |= j & -j;
            }
            uint cross = left | right;
            if ((inner | outer | cross) != (core ^ ends) || (left && right) || (cross && !outer) ||
                (!cross && std::popcount(inner) < 2) || (outer && !fixedWeight(c)))
                continue;
            if (left)
                std::swap(a, b);
            // Traverse incidence on the narrower endpoint. The
            // opposite (hotter) side consumes a cached subtotal.
            if (cross && !chord &&
                columns[tree.nodes[a].column].maximum[tree.edge(a, pivot)] >
                    columns[tree.nodes[c].column].maximum[tree.edge(c, pivot)]) {
                std::swap(a, c);
                std::swap(outer, cross);
            }
            if (!capacity)
                return true; // structural preflight, no allocation
            auto index = std::make_shared<Triple>();
            index->a = a;
            index->b = b;
            index->c = c;
            index->inner = inner;
            index->outer = outer;
            index->cross = cross;
            // Equal unweighted endpoint domains and identical incident
            // slots give a transposition of the entire term. Keep one
            // triangular half of the support, including the diagonal.
            const auto &xcol = columns[tree.nodes[a].column];
            const auto &ycol = columns[tree.nodes[b].column];
            index->symmetric = !cross && !chord && !tree.changing(a) && !tree.changing(b) &&
                               !(tree.nodes[a].roles & ~xcol.common) &&
                               !(tree.nodes[b].roles & ~ycol.common) && xcol.vertices == ycol.vertices;
            for (uint bits = inner | outer; bits && index->symmetric; bits &= bits - 1) {
                uint i = std::countr_zero(bits);
                index->symmetric = tree.edge(i, a) == tree.edge(i, b);
            }
            // One full interior bounds all possible keys. A chord
            // filters that support before any private table is sized.
            const auto &node = tree.nodes[pivot];
            // Store base-only incidences in expansion order. An
            // interior with matching slots can consume the same
            // list if its domain is contained in the pivot domain.
            for (uint bits = inner; bits; bits &= bits - 1) {
                uint i = std::countr_zero(bits);
                if (tree.edge(i, a) != tree.edge(pivot, a) || tree.edge(i, b) != tree.edge(pivot, b) ||
                    tree.edge(i, c) != tree.edge(pivot, c))
                    continue;
                const auto &other = tree.nodes[i];
                const auto &col = columns[other.column];
                if ((node.roles & ~(other.roles | col.common)) == 0)
                    index->reuse |= 1u << i;
            }
            size_t budget = 1u << 25;
            std::array<std::vector<uint>, 3> choices;
            for (uint x : columns[node.column].vertices) {
                if ((rows.masks[x] & node.roles) != node.roles)
                    continue;
                const uint to[] = {a, b, c};
                size_t base[3];
                for (uint d = 0; d < 3; ++d) {
                    auto &out = choices[d];
                    out.clear();
                    uint role = tree.nodes[to[d]].roles, slot = tree.edge(pivot, to[d]);
                    auto take = [&](uint y) {
                        if ((rows.masks[y] & role) == role)
                            out.push_back(y);
                    };
                    for (uint y : rows.neighbors(x, slot))
                        take(y);
                    base[d] = out.size();
                    for (uint p = delta.scratch[x]; p != Delta::none; p = delta.links[p].next)
                        if (delta.links[p].edge == rows.runs->edge[slot])
                            take(delta.links[p].to);
                    if (out.size() > 256)
                        return false;
                }
                const size_t count = choices[0].size() * choices[1].size() * choices[2].size();
                if (!count)
                    continue;
                if (count > budget)
                    return false;
                budget -= count;
                const auto old = index->baseIds.size();
                for (size_t iu = 0; iu < choices[0].size(); ++iu)
                    for (size_t iv = 0; iv < choices[1].size(); ++iv) {
                        const uint u = choices[0][iu], v = choices[1][iv];
                        if (index->symmetric && u > v)
                            continue;
                        if (chord) {
                            auto row = rows.neighbors(u, chord);
                            if (!std::binary_search(row.begin(), row.end(), v))
                                continue;
                        }
                        if (!index->pairs.insert(u, v, capacity))
                            return false;
                        uint id = index->pairs.lookup(u, v);
                        for (size_t iw = 0; iw < choices[2].size(); ++iw) {
                            uint w = choices[2][iw];
                            uint off;
                            if (!index->triples.insert(id, w, capacity, &off))
                                return false;
                            if (index->reuse && iu < base[0] && iv < base[1] && iw < base[2]) {
                                if (index->baseIds.size() == 2 * capacity) {
                                    index->reuse = 0;
                                    index->baseIds = {};
                                    index->ranges = {};
                                } else
                                    index->baseIds.push_back(off);
                            }
                        }
                    }
                if (index->reuse && index->baseIds.size() != old)
                    index->ranges.emplace_back(x, index->baseIds.size());
            }
            if (cross) {
                index->first.assign(index->pairs.keys.size(), CyclePairs::absent);
                for (uint id = 0; id < index->triples.keys.size(); ++id) {
                    uint ab = index->triples.vertex(id, 0);
                    uint w = index->triples.vertex(id, 1), v = index->pairs.vertex(ab, 1);
                    if (!index->other.insert(w, v, capacity))
                        return false;
                    index->opposite.push_back(index->other.lookup(w, v));
                    index->next.push_back(index->first[ab]);
                    index->first[ab] = id;
                }
            }
            tree.triple = std::move(index);
            return true;
        }
    }
    return false;
}
