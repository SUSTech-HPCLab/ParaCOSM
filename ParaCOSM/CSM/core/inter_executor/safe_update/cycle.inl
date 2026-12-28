// Included by probe.hpp after the complete Probe declaration.
namespace paracosm::safe_update {

template <int N, bool Left, bool CheckPrefix, int D> inline void Probe::arm(uint v, const uint *labels) {
    constexpr int cut = (N - 1) / 2;
    constexpr int len = Left ? cut : N - 1 - cut;
    constexpr int k = Left ? D : N - 3 - D;
    auto visit = [&](uint w) {
        if constexpr (!Left && D + 1 == len) {
            if (!(occupied[(w / 64) % occupied.size()] & (uint64_t{1} << (w % 64))))
                return;
        }
        if constexpr (CheckPrefix) {
            if (std::find(path.begin(), path.begin() + prefix, w) != path.begin() + prefix)
                return;
        }
        if (w == a || w == b || std::find(walk, walk + D, w) != walk + D)
            return;
        if constexpr (D + 1 < len) {
            walk[D] = w;
            arm<N, Left, CheckPrefix, D + 1>(w, labels);
        } else {
            auto &h = heads[w % heads.size()];
            if constexpr (Left) {
                auto &word = occupied[(w / 64) % occupied.size()];
                const auto bit = uint64_t{1} << (w % 64);
                Entry x{w, {}, (word & bit) ? h : -1};
                word |= bit;
                std::copy_n(walk, D, x.inner);
                h = static_cast<uint16_t>(used);
                table[used++] = x;
            } else {
                for (int i = h; i >= 0; i = table[i].next) {
                    auto &x = table[i];
                    if (x.mid != w)
                        continue;
                    bool ok = true;
                    for (int j = 0; j < cut - 1; ++j)
                        for (int t = 0; t < D; ++t)
                            ok &= x.inner[j] != walk[t];
                    total += ok;
                    if (total >= cap)
                        return;
                }
            }
        }
    };
    auto next = rows.neighbors(v, labels[k]);
    for (size_t i = 0; i < next.size(); ++i) {
#if defined(__GNUC__) || defined(__clang__)
        if constexpr (D + 1 < len) {
            if (i + 4 < next.size()) {
                const auto future = next[i + 4];
                __builtin_prefetch(rows.offsets + rows.stride * future + labels[Left ? k + 1 : k - 1]);
                __builtin_prefetch(head.address(future));
            }
        }
#endif
        visit(next[i]);
        if (total >= cap || used >= 65536) [[unlikely]]
            return;
    }
    for (uint p = head[v]; p != none; p = links[p].next) {
        auto w = links[p].to;
        if (links[p].label != labels[k])
            continue;
        visit(w);
        if (total >= cap || used >= 65536) [[unlikely]]
            return;
    }
}
template <int N, bool CheckPrefix> inline bool Probe::meet(const uint *labels) {
    used = 0;
    occupied.fill(0);
    arm<N, true, CheckPrefix>(a, labels);
    if (used >= 65536)
        return false;
    if (used)
        arm<N, false, CheckPrefix>(b, labels);
    return true;
}
// A failed join has only built the left table. DFS can retry
// the original prefix without rolling back any match counts.
template <bool CheckPrefix>
inline bool Probe::joinPath(size_t n, const Directions &route, uint left, uint right, size_t depth) {
    a = left;
    b = right;
    prefix = depth;
    const uint *labels = route.fwd.data();
    auto x = rows.neighbors(a, labels[0]).size();
    auto y = rows.neighbors(b, labels[n - 1]).size();
    auto empty = [&](uint u, uint label) {
        for (uint p = head[u]; p != none; p = links[p].next)
            if (links[p].label == label)
                return false;
        return true;
    };
    if ((!x && empty(a, labels[0])) || (!y && empty(b, labels[n - 1])))
        return true;
    if (n >= 4) {
        // Estimate two-hop fanout, counting a nonempty delta list
        // as one possible continuation. Only a zero proves emptiness.
        auto paths = [&](uint root, const uint *sequence) {
            size_t count = 0;
            auto add = [&](uint w) {
                if (w != a && w != b)
                    count += rows.neighbors(w, sequence[1]).size() + (head[w] != none);
            };
            for (uint w : rows.neighbors(root, sequence[0]))
                add(w);
            for (uint p = head[root]; p != none; p = links[p].next)
                if (links[p].label == sequence[0])
                    add(links[p].to);
            return count;
        };
        x = paths(a, route.fwd.data());
        y = paths(b, route.rev.data());
        if (!x || !y)
            return true;
    }
    // Put higher fanout on the shorter arm, or build the smaller
    // table when both arms have the same length.
    if ((n % 2 == 0 && x < y) || (n % 2 != 0 && x > y)) {
        std::swap(a, b);
        labels = route.rev.data();
    }
    if (!table)
        table.reset(new Entry[65536]);
    switch (n) {
    case 3: return meet<5, CheckPrefix>(labels);
    case 4: return meet<6, CheckPrefix>(labels);
    case 5: return meet<7, CheckPrefix>(labels);
    case 6: return meet<8, CheckPrefix>(labels);
    case 7: return meet<9, CheckPrefix>(labels);
    case 8: return meet<10, CheckPrefix>(labels);
    default: return false;
    }
}

} // namespace paracosm::safe_update
