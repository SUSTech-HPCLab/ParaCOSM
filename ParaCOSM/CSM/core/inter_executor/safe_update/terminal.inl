// Included from probe.hpp
namespace paracosm::safe_update {

// A terminal join of at most four independent roles, one with a free
// leaf. Count injective assignments by inclusion-exclusion over equal
// roles. The block containing the first role uses the degree-weighted
// common-neighbour count. With <2^24 vertices even 4! * n^5 fits in
// 128 bits. Saturate only after subtracting the collision terms.
inline bool Probe::finishWeighted(uint bound, uint pending) {
    const uint required = index->parent | index->pendant;
    if ((pending & required) != required || std::popcount(pending) > 5)
        return false;
    const auto &types = *rows.runs;
    uint keys[4]{}, roles[4]{};
    uint left = pending ^ index->pendant, size = 0;
    while (left) {
        const uint i = std::countr_zero(size ? left : index->parent);
        const auto &a = types.roles[i];
        const uint parents = a.adjacent & ~index->pendant;
        if (parents & ~(bound & index->small))
            return false;
        for (uint m = parents; m; m &= m - 1) {
            const uint j = std::countr_zero(m);
            const auto bit = index->bit(path[j], a.slot[j]);
            if (!bit)
                return false;
            keys[size] |= bit;
        }
        roles[size++] = i;
        left ^= 1u << i;
    }
    const uint end = 1u << size;
    uint united[16]{};
    uint64_t ways[16];
    for (uint m = 1; m < end; ++m) {
        uint key = united[m & (m - 1)] | keys[std::countr_zero(m)];
        united[m] = key;
        ways[m] = (m & 1) ? weighted[key] : counts[key];
    }
    // Exclude used vertices from all intersections in which they occur.
    for (uint m = bound; m; m &= m - 1) {
        const uint j = std::countr_zero(m);
        uint hit = 0;
        for (uint k = 0; k < size; ++k) {
            const auto &a = types.roles[roles[k]];
            if (!(types.conflict[roles[k]] & (1u << j)) || (a.adjacent & (1u << j)))
                continue;
            uint p = a.adjacent & bound;
            for (; p; p &= p - 1) {
                uint i = std::countr_zero(p);
                if (!adjacent(path[j], path[i], a.slot[i]))
                    break;
            }
            if (!p)
                hit |= 1u << k;
        }
        const uint w = hit & 1 ? degree(path[j], index->weight) : 0;
        for (uint s = hit; s; s = (s - 1) & hit)
            ways[s] -= s & 1 ? w : 1;
    }
    // Group partitions by the block containing the least set bit.
    // Its Mobius coefficient is (-1)^(k-1) * (k-1)! for block size k.
    using Wide = unsigned __int128;
    Wide dp[16]{1};
    constexpr uint factorial[] = {1, 1, 2, 6};
    for (uint m = 1; m < end; ++m) {
        const uint first = m & (0u - m);
        for (uint s = m; s; s = (s - 1) & m) {
            if (!(s & first))
                continue;
            const uint k = std::popcount(s);
            const Wide term = dp[m ^ s] * ways[s] * factorial[k - 1];
            dp[m] += (k & 1) ? term : -term;
        }
    }
    total += std::min<Wide>(cap - total, dp[end - 1]);
    return true;
}

inline bool Probe::foldTerminal(uint bound, uint pending) {
    const auto &types = *rows.runs;
    // Once every parent is fixed, an independent role can be
    // eliminated even if a more constrained role shares its domain.
    // Every completion of that role necessarily uses one choice.
    for (uint m = pending; m; m &= m - 1) {
        const uint i = std::countr_zero(m);
        const auto &a = types.roles[i];
        if ((a.adjacent | index->blocks[i]) & pending)
            continue;
        size_t available;
        if (std::has_single_bit(a.adjacent)) {
            const uint j = std::countr_zero(a.adjacent);
            available = degree(path[j], a.slot[j]);
        } else {
            if (counts.empty() || (a.adjacent & ~index->small))
                continue;
            uint key = 0, parents = a.adjacent;
            for (; parents; parents &= parents - 1) {
                const uint j = std::countr_zero(parents);
                const uint bit = index->bit(path[j], a.slot[j]);
                if (!bit)
                    break;
                key |= bit;
            }
            if (parents)
                continue;
            available = counts[key];
        }
        // The anchor has not been inserted. Subtract only actual
        // common neighbours among already bound, distinct vertices.
        for (uint k = bound & types.conflict[i] & ~a.adjacent; k; k &= k - 1) {
            uint v = path[std::countr_zero(k)];
            uint p = a.adjacent;
            for (; p; p &= p - 1) {
                const uint j = std::countr_zero(p);
                if (!adjacent(path[j], v, a.slot[j]))
                    break;
            }
            available -= !p;
        }
        const size_t used = std::popcount(pending & index->consumes[i]);
        if (available <= used)
            return true;
        const size_t factor = available - used;
        if (std::has_single_bit(pending)) {
            total += std::min(cap - total, factor);
            return true;
        }
        const auto before = total;
        typedDfs(bound, pending ^ (1u << i));
        const auto added = total - before;
        total = added > (cap - before) / factor ? cap : before + added * factor;
        return true;
    }
    return false;
}

} // namespace paracosm::safe_update
