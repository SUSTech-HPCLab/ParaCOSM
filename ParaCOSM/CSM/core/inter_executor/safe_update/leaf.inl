// Included by probe.hpp after the complete Probe declaration.
namespace paracosm::safe_update {

// The index summarizes static neighbours only. A clear bit proves
// absence. On collisions, saturated counts or multiple exclusions
// use the original exact test. Always inspect the visible links.
inline size_t Probe::leaf(const Step &step, size_t d) const {
    const uint u = path[step.back.front().parent];
    auto unknown = std::span<const uint>(step.same).subspan(step.boundNeighbors);
    if (step.localLeaf && projected) {
        const uint info = projected[u];
        if ((info >> 16) != 65535 && (unknown.empty() ||
            (unknown.size() == 1 && unknown.front() < d &&
             !(info & (1u << (path[unknown.front()] & 15)))))) {
            size_t n = info >> 16;
            for (uint p = head[u]; p != none; p = links[p].next)
                n += links[p].label == step.label && (unknown.empty() || links[p].to != path[unknown.front()]);
            return n - step.boundNeighbors;
        }
    }
    auto list = rows.range(u, step.label);
    size_t count = list.size();
    if (unknown.empty() && head[u] == none)
        return count - step.boundNeighbors;
    // The last member of a paired group has an unbound sibling.
    // Only a bound exclusion can remove a candidate here.
    if (unknown.size() == 1 && unknown.front() < d && count <= 12) {
        const uint excluded = path[unknown.front()];
        for (uint w : list)
            count -= w == excluded;
        for (uint p = head[u]; p != none; p = links[p].next)
            count += links[p].label == step.label && links[p].to != excluded;
        return count - step.boundNeighbors;
    }
    // Bound path vertices are distinct, so each candidate can be
    // excluded at most once. Do not inspect a still-unbound sibling.
    if (unknown.size() == 2 && unknown[0] < d && unknown[1] < d && count <= 12) {
        const uint x = path[unknown[0]], y = path[unknown[1]];
        for (uint w : list)
            count -= (w == x) | (w == y);
        for (uint p = head[u]; p != none; p = links[p].next)
            count += links[p].label == step.label && links[p].to != x && links[p].to != y;
        return count - step.boundNeighbors;
    }
    // Avoid constructing hash tables on medium rows just to count.
    // Reuse the exact size and membership of a hub under this
    // frozen prefix, even when no exclusion has to be tested.
    if (list.size() >= 64 && work >= 128 && list.size() <= 32768) {
        auto &h = hubs[(u + 5 * step.label) % hubs.size()];
        if (h.vertex != u || h.label != step.label)
            inHub(u, u, step.label); // populate, unless the merged row is too large
        if (h.vertex == u && h.label == step.label) {
            size_t n = h.count - step.boundNeighbors;
            for (uint k : unknown)
                if (k < d)
                    n -= inHub(u, path[k], step.label);
            return n;
        }
    }
    for (uint k : unknown)
        if (k < d)
            count -= list.size() <= 12
                ? std::find(list.begin(), list.end(), path[k]) != list.end()
                : std::binary_search(list.begin(), list.end(), path[k]);
    for (uint p = head[u]; p != none; p = links[p].next)
        if (links[p].label == step.label) {
            bool unused = true;
            for (uint k : unknown)
                if (k < d && path[k] == links[p].to)
                    unused = false;
            count += unused;
        }
    return count - step.boundNeighbors;
}

inline size_t Probe::pairCount(const Step &x, const Step &y, size_t d) const {
    uint u = path[x.back.front().parent], v = path[y.back.front().parent];
    if (u == v) {
        const size_t n = leaf(x, d);
        return n ? std::min<uint64_t>(cap, uint64_t(n) * (n - 1)) : 0;
    }
    auto a = rows.range(u, x.label), b = rows.range(v, x.label);
    if (a.size() > b.size()) {
        std::swap(u, v);
        std::swap(a, b);
    }
    if (a.empty() && head[u] == none)
        return 0;
    // Multiple branches can reuse the unfiltered intersection. Only
    // cache it within this frozen update. Subtract each bound vertex
    // from both sets and, if present in both, from the intersection.
    if (y.reusePair && b.size() >= 4 && work >= 128) {
        auto &r = overlaps[(31 * u + 7 * v + x.label) % overlaps.size()];
        if (r.a != u || r.b != v || r.label != x.label) {
            uint na = a.size(), nb = b.size(), both = 0;
            for (uint w : a)
                both += has(v, w, 0, x.label);
            for (uint p = head[u]; p != none; p = links[p].next)
                if (links[p].label == x.label) {
                    ++na;
                    both += has(v, links[p].to, 0, x.label);
                }
            for (uint p = head[v]; p != none; p = links[p].next)
                nb += links[p].label == x.label;
            r = {u, v, x.label, na, nb, both};
            havePairs = true;
        }
        uint na = r.na, nb = r.nb, common = r.both;
        for (uint k : x.same) {
            const bool l = has(u, path[k], 0, x.label);
            const bool h = has(v, path[k], 0, x.label);
            na -= l;
            nb -= h;
            common -= l && h;
        }
        return std::min<uint64_t>(cap, uint64_t(na) * nb - common);
    }
    auto allowed = [&](uint w) {
        for (uint k : x.same)
            if (path[k] == w)
                return false;
        return true;
    };
    auto members = [&](auto list, uint z, auto fn) {
        for (uint w : list)
            if (allowed(w))
                fn(w);
        for (uint p = head[z]; p != none; p = links[p].next)
            if (links[p].label == x.label && allowed(links[p].to))
                fn(links[p].to);
    };
    // Each admissible smaller-side candidate contributes |B| minus
    // its own membership in B. Resolve the second range only once.
    if (b.size() <= 12) {
        size_t nb = 0, na = 0, common = 0;
        members(b, v, [&](uint) { ++nb; });
        if (!nb)
            return 0;
        members(a, u, [&](uint w) {
            ++na;
            for (uint z : b)
                common += w == z;
            for (uint p = head[v]; p != none; p = links[p].next)
                common += w == links[p].to;
        });
        return std::min<uint64_t>(cap, uint64_t(na) * nb - common);
    }
    size_t nb = leaf(v == path[y.back.front().parent] ? y : x, d);
    if (!nb)
        return 0;
    uint64_t pairs = 0;
    members(a, u, [&](uint w) { pairs += nb - has(v, w, 0, x.label); });
    return std::min<uint64_t>(cap, pairs);
}

} // namespace paracosm::safe_update
