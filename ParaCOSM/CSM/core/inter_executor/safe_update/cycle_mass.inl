// Included inside Quotient::State. A node carries the product of its
// hanging subtrees and fixed-neighbour gates, not its cycle constraints.
Wide weight(uint i, uint x) const {
    return tree.changing(i) ? product(i, key(i, x)) : Wide{1};
}

template<class Emit>
void visible(uint x, uint i, uint j, Emit emit) const {
    uint slot = tree.edge(i, j);
    for (uint y : rows.neighbors(x, slot))
        if (valid(j, y))
            emit(y);
    for (uint p = headAt(x); p != Delta::none; p = delta.links[p].next) {
        const auto &e = delta.links[p];
        if (e.edge == rows.runs->edge[slot] && valid(j, e.to))
            emit(e.to);
    }
}

// Path interiors are independent conditional on a pair of
// endpoints. Joining a new path with all the other current masses
// accounts for the cross term exactly once, even for a repeated edge.
std::array<std::vector<Wide>, 2> subtotal;
// Changes to the rest of the cycle contribute a per-vertex factor.
// During restore, accumulate it before the first postorder pass through
// the attachment. Afterwards send only its increment up the tree.
void addMarginal(uint x, Wide diff) {
    const uint i = tree.anchor, k = key(i, x);
    marginal[k] += diff;
    if (ready)
        propagate(i, x, diff * product(i, k, limit, true));
}

// The attachment may itself be an interior of a two-hop path. Keep
// only completed interiors at each pair, in this worker's prefix.
// A newly completed interior receives the current product once. Later
// changes of the other paths visit only this pair's visible interiors.
struct Incidence { uint vertex, next; };
std::vector<uint> firstPivot;
std::vector<Incidence> pivots;
void sendToPivots(uint id, Wide diff) {
    if (!diff)
        return;
    for (uint k = firstPivot[id]; k != CyclePairs::absent; k = pivots[k].next)
        addMarginal(pivots[k].vertex,diff);
}

void addPath(uint side, uint x, uint y, Wide change, uint pivot = UINT32_MAX) {
    const uint id = tree.pairs->lookup(x, y);
    if (id == CyclePairs::absent)
        return;
    auto *bucket = mass.data() + size_t(id) * tree.ways;
    if (tree.pivotSide != limit) {
        Wide delta = change * weight(tree.path[0],x) * weight(tree.path[1],y);
        for (uint k = 0; k < tree.ways; ++k)
            if (k != side && k != tree.pivotSide)
                delta *= bucket[k];
        if (side == tree.pivotSide) {
            pivots.push_back({pivot,firstPivot[id]});
            firstPivot[id] = pivots.size()-1;
            addMarginal(pivot,delta);
        } else {
            bucket[side] += change;
            sendToPivots(id,delta);
        }
        return;
    }
    bucket[side] += change;
    Wide diff = change;
    if (tree.ways == 2)
        diff *= bucket[side ^ 1];
    else
        for (uint k = 0; k < tree.ways; ++k)
            if (k != side)
                diff *= bucket[k];
    if (diff) {
        if (tree.lifted()) {
            if (tree.anchor == tree.path[0])
                addMarginal(x, diff * weight(tree.path[1], y));
            else
                addMarginal(y, diff * weight(tree.path[0], x));
            return;
        }
        Wide left = weight(tree.path[0], x), right = weight(tree.path[1], y);
        cycleSum += diff * left * right;
        for (uint end = 0; end < 2; ++end) {
            if (tree.pairs->cached[end]) {
                uint k = key(tree.path[end], end ? y : x);
                uint c = tree.pairs->cache(end, k);
                if (c != CyclePairs::absent)
                    subtotal[end][c] += diff * (end ? left : right);
            }
        }
    }
}

void pivotChange(uint side, uint z, Wide change) {
    uint i = tree.path[side + 2];
    visible(z, i, tree.path[0], [&](uint x) {
        visible(z, i, tree.path[1], [&](uint y) { addPath(side, x, y, change, z); });
    });
}

// A sparse core tuple may use one data edge for several constraints.
// Count all missing constraints and credit only the transition to zero.
std::vector<uint8_t> pending;

Wide tupleWeight(uint id, uint except = limit) const {
    Wide value = 1;
    for (uint m = tree.core & ~(1u << except); m; m &= m - 1) {
        uint i = std::countr_zero(m);
        value *= weight(i, tree.sparse->tuples[id][i]);
    }
    return value;
}

#include "triple_mass.inl"

void cycleChange(uint i, uint v, Wide change) {
    if (tree.triple) {
        if (tree.triple->c == i)
            cycleSum += joined[key(i,v)]*change;
        else
            expandTriple(i,v,change);
        return;
    }
    if (tree.folded) {
        cycleSum += change * (*tree.marginal)[key(i, v)];
        return;
    }
    if (tree.sparse) {
        const auto &core = *tree.sparse;
        for (uint id = core.first[i][key(i, v)]; id != Core::none; id = core.next[i][id])
            if (!pending[id])
                cycleSum += change * tupleWeight(id, i);
        return;
    }
    if (tree.pairs->keys.empty())
        return;
    for (uint side = 0; side < tree.ways; ++side)
        if (i == tree.path[side + 2]) {
            pivotChange(side, v, change);
            return;
        }
    const auto &pairs = *tree.pairs;
    const uint end = i == tree.path[1];
    const uint other = tree.path[end ^ 1];
    const uint k = key(i, v), cache = pairs.cache(end, k);
    if (cache != CyclePairs::absent)
        cycleSum += change * subtotal[end][cache];
    for (uint j = pairs.first[end][k]; j != CyclePairs::absent; j = pairs.next[end][j]) {
        const auto *bucket = mass.data() + size_t(j) * tree.ways;
        if (tree.pivotSide != limit) {
            Wide contribution = change * weight(other,pairs.vertex(j,end^1));
            for (uint s = 0; s < tree.ways; ++s)
                if (s != tree.pivotSide)
                    contribution *= bucket[s];
            sendToPivots(j,contribution);
            continue;
        }
        Wide diff = change * bucket[0] * bucket[1];
        for (uint s = 2; s < tree.ways; ++s)
            diff *= bucket[s];
        if (!diff)
            continue;
        const uint y = pairs.vertex(j, end ^ 1);
        if (tree.lifted()) {
            addMarginal(y, diff);
            continue;
        }
        if (cache == CyclePairs::absent)
            cycleSum += diff * weight(other, y);
        if (pairs.cached[end ^ 1]) {
            uint c = pairs.cache(end ^ 1, key(other, y));
            if (c != CyclePairs::absent)
                subtotal[end ^ 1][c] += diff;
        }
    }
}

void initializeCycle() {
    if (tree.triple) {
        initializeTriple();
        return;
    }
    if (tree.folded) {
        for (uint k = 0; k < tree.marginal->size(); ++k)
            if ((*tree.marginal)[k])
                cycleSum += (*tree.marginal)[k] * product(tree.anchor, k);
        return;
    }
    if (tree.sparse) {
        const auto &core = *tree.sparse;
        pending.resize(core.tuples.size());
        for (uint id = 0; id < core.tuples.size(); ++id) {
            const auto &path = core.tuples[id];
            for (auto e : core.edges)
                if (!Core::present(rows, delta, initialHead(path[e.left]), path[e.left], path[e.right], e.slot))
                    ++pending[id];
            if (!pending[id])
                cycleSum += tupleWeight(id);
        }
        return;
    }
    const auto &pairs = *tree.pairs;
    for (uint end = 0; end < 2; ++end)
        subtotal[end].resize(pairs.cached[end]);
    mass.resize(pairs.keys.size() * tree.ways);
    if (mass.empty())
        return;
    if (tree.pivotSide != limit) {
        firstPivot.assign(pairs.keys.size(),CyclePairs::absent);
        pivots.reserve(tree.incidences);
    }
    const bool fixedEdge = tree.path[3] == limit &&
                           !(tree.replay & (1u << tree.edge(tree.path[0], tree.path[1])));
    if (fixedEdge)
        for (size_t j = 1; j < mass.size(); j += 2)
            mass[j] = 1;
    for (uint side = 0; side < (fixedEdge ? 1u : tree.ways); ++side) {
        uint i = tree.path[side + 2];
        if (i == limit) {
            // A labelled direct edge closes the triangle.
            uint a = tree.path[0], b = tree.path[1];
            for (uint x : plan.columns[tree.nodes[a].column].vertices)
                if (valid(a, x))
                    visible(x, a, b, [&](uint y) { addPath(side, x, y, 1); });
        } else {
            for (uint x : plan.columns[tree.nodes[i].column].vertices) {
                if (!valid(i, x))
                    continue;
                Wide v = side == tree.pivotSide ? 1 : weight(i, x);
                if (v)
                    pivotChange(side, x, v);
            }
        }
    }
}

// All gate and child changes have been applied, but neither direction
// of the new edge is visible to the two old-neighbour traversals yet.
void extendCycle(uint z, uint v, uint slot) {
    if (tree.triple) {
        for (uint m = tree.triple->inner | tree.triple->outer | tree.triple->cross; m; m &= m-1) {
            uint i = std::countr_zero(m);
            if (valid(i,z))
                if (Wide w = weight(i,z))
                    expandTriple(i,z,w,slot,v);
        }
        return;
    }
    if (tree.sparse) {
        const auto &core = *tree.sparse;
        for (auto e : core.edges) {
            if (e.slot != slot || !valid(e.left, z) || !valid(e.right, v))
                continue;
            for (uint id = core.first[e.left][key(e.left, z)]; id != Core::none; id = core.next[e.left][id])
                if (core.tuples[id][e.right] == v && !--pending[id])
                    cycleSum += tupleWeight(id);
        }
        return;
    }
    uint a = tree.path[0], b = tree.path[1];
    for (uint side = 0; side < tree.ways; ++side) {
        uint i = tree.path[side + 2];
        if (i == limit) {
            if (slot == tree.edge(a, b) && valid(a, z) && valid(b, v))
                addPath(side, z, v, 1);
            continue;
        }
        if (!valid(i, z))
            continue;
        bool left = slot == tree.edge(i, a) && valid(a, v);
        bool right = slot == tree.edge(i, b) && valid(b, v);
        if (!left && !right)
            continue;
        Wide w = side == tree.pivotSide ? 1 : weight(i, z);
        if (!w)
            continue;
        if (left)
            visible(z, i, b, [&](uint y) { addPath(side, v, y, w, z); });
        if (right)
            visible(z, i, a, [&](uint x) { addPath(side, x, v, w, z); });
        // A homomorphism may use this same edge for both legs.
        // Injectivity is imposed later by the sum over quotient terms.
        if (left && right)
            addPath(side, v, v, w, z);
    }
}
