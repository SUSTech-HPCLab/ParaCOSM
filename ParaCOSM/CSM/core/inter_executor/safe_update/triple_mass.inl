// Included in State. An interior update contributes its difference
// times the other factors at this key. Cache the marginal used by a
// changing third endpoint, or by the outer or crossing paths.
std::vector<Wide> outerMass, joined;

std::vector<Wide> crossMass;
static Wide combine(const std::vector<Wide> &table, uint mask, uint id) {
    auto p = table.data() + size_t(id) * std::popcount(mask);
    Wide result = 1;
    for (; mask; mask &= mask - 1)
        result *= *p++;
    return result;
}

// With two overlapping groups (A,B) and (C,B), cache the subtotal
// at (C,B). Changes at (A,B) traverse just the associated triples.
// Only the current product can contribute, even if a key was present
// in the support on the union graph.
void joinTriple(uint i, uint u, uint v, uint w, Wide change) {
    const auto &t = *tree.triple;
    if (t.symmetric && u > v)
        return;
    const bool cross = t.cross & (1u << i);
    const bool inner = t.inner & (1u << i);
    const uint pair = (cross ? t.other : t.pairs).lookup(u, v);
    if (pair == CyclePairs::absent)
        return;
    const uint id = inner ? t.triples.lookup(pair, w) : pair;
    if (id == CyclePairs::absent)
        return;
    uint mask = inner ? t.inner : cross ? t.cross : t.outer;
    auto &table = inner ? mass : cross ? crossMass : outerMass;
    auto *bucket = table.data() + size_t(id) * std::popcount(mask);
    Wide diff = change;
    for (; mask; mask &= mask - 1, ++bucket) {
        if (uint(std::countr_zero(mask)) == i)
            *bucket += change;
        else
            diff *= *bucket;
    }
    if (!diff)
        return;
    if (cross || (!inner && !t.cross)) {
        cycleSum += diff * joined[pair];
    } else if (!inner) {
        diff *= weight(t.a, u) * weight(t.b, v);
        for (uint k = t.first[pair]; k != CyclePairs::absent; k = t.next[k]) {
            Wide part = diff * combine(mass, t.inner, k);
            if (part) {
                part *= weight(t.c, t.triples.vertex(k, 1));
                uint cb = t.opposite[k];
                joined[cb] += part;
                cycleSum += part * combine(crossMass, t.cross, cb);
            }
        }
    } else {
        contribute(t, pair, id, u, v, w, diff);
    }
}

void contribute(const Triple &t, uint pair, uint id, uint u, uint v, uint w, Wide diff) {
    diff *= weight(t.a, u) * weight(t.b, v);
    if (t.symmetric && u != v)
        diff *= 2;
    if (!t.outer) {
        if (tree.changing(t.c))
            joined[key(t.c, w)] += diff;
        cycleSum += diff * weight(t.c, w);
    } else {
        diff *= weight(t.c, w);
        if (!t.cross)
            joined[pair] += diff;
        diff *= combine(outerMass, t.outer, pair);
        if (t.cross) {
            uint cb = t.opposite[id];
            joined[cb] += diff;
            diff *= combine(crossMass, t.cross, cb);
        }
        cycleSum += diff;
    }
}

// An edge may serve several legs of one homomorphism. Enumerate
// precisely the assignments using it on a nonempty subset of legs.
// All other legs still see the old private heads.
void expandTriple(uint i, uint x, Wide amount, uint slot = 0, uint added = 0) {
    const auto &t = *tree.triple;
    const bool full = t.inner & (1u << i);
    const uint firstRole = (t.cross & (1u << i)) ? t.c : t.a;
    auto hits = [&](uint j) { return slot && tree.edge(i, j) == slot && valid(j, added); };
    if (slot && !hits(firstRole) && !hits(t.b) && !(full && hits(t.c)))
        return;
    auto walk = [&](uint j, auto visit) {
        visible(x, i, j, [&](uint y) { visit(y, false); });
        if (hits(j))
            visit(added, true);
    };
    walk(firstRole, [&](uint u, bool first) {
        walk(t.b, [&](uint v, bool second) {
            if (full) {
                if (!slot || first || second)
                    walk(t.c, [&](uint w, bool) { joinTriple(i, u, v, w, amount); });
                else if (hits(t.c))
                    joinTriple(i, u, v, added, amount);
            } else if (!slot || first || second) {
                joinTriple(i, u, v, 0, amount);
            }
        });
    });
}

void initializeTriple() {
    const auto &t = *tree.triple;
    mass.resize(t.triples.keys.size() * std::popcount(t.inner));
    outerMass.resize(t.pairs.keys.size() * std::popcount(t.outer));
    if (t.cross) {
        crossMass.resize(t.other.keys.size() * std::popcount(t.cross));
        joined.resize(t.other.keys.size());
    } else if (t.outer)
        joined.resize(t.pairs.keys.size());
    else if (tree.changing(t.c))
        joined.resize(plan.columns[tree.nodes[t.c].column].vertices.size());
    // Initialize the base-only interiors together, then reduce in
    // dictionary order. Later slices restore from visible heads.
    uint reuse = seed ? 0 : t.reuse;
    if (reuse) {
        const size_t stride = std::popcount(t.inner);
        uint first = 0;
        for (auto [x, end] : t.ranges) {
            for (uint bits = reuse; bits; bits &= bits - 1) {
                const uint i = std::countr_zero(bits);
                Wide amount = valid(i, x) ? weight(i, x) : 0;
                if (!amount)
                    continue;
                auto *column = mass.data() + std::popcount(t.inner & ((1u << i) - 1));
                for (uint k = first; k < end; ++k)
                    column[stride * t.baseIds[k]] += amount;
            }
            first = end;
        }
        // If an inner path is missing, its normal insertion below
        // materializes the product. With crossing paths the first
        // outer insertion will populate the opposite marginal.
        if (reuse == t.inner && !t.cross)
            for (uint id = 0; id < t.triples.keys.size(); ++id)
                if (Wide diff = combine(mass, t.inner, id)) {
                    uint pair = t.triples.vertex(id, 0);
                    contribute(t, pair, id, t.pairs.vertex(pair, 0), t.pairs.vertex(pair, 1),
                               t.triples.vertex(id, 1), diff);
                }
    }
    for (uint m = (t.inner & ~reuse) | t.outer | t.cross; m; m &= m - 1) {
        uint i = std::countr_zero(m);
        for (uint x : plan.columns[tree.nodes[i].column].vertices)
            if (valid(i, x))
                if (Wide w = weight(i, x))
                    expandTriple(i, x, w);
    }
}
