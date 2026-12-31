// Included by probe.hpp after the complete Probe declaration.
namespace paracosm::safe_update {

inline size_t Probe::cacheSlot(uint x, uint y, size_t tag) {
    if (!validSlots) {
        validSlots = memoSize / 4;
        std::fill_n(depths.begin(), validSlots, 0);
    }
    if (validSlots < memoSize && work >= memoSize) {
        std::fill(depths.begin() + validSlots, depths.end(), 0);
        validSlots = memoSize;
    }
    return (x * 337u + y * 38u + tag * 71u) & (validSlots - 1);
}
inline void Probe::factorLeaves(std::span<const Step> plan, size_t d) {
    const auto &last = plan.back();
    const size_t n = plan.size() - (last.paired ? 2 : 1);
    if (!last.paired && d == n && !last.leafA) {
        total += std::min(leaf(last, d), cap - total);
        return;
    }
    auto calc = [&] { return last.paired ? pairCount(plan[n], last, d) : leaf(last, d); };
    size_t factor;
    if (last.leafA && work >= 128) {
        const uint x = path[last.leafA], y = path[last.leafB];
        // A truncated plan ends in one such leaf group. Separate
        // its cache tag from all ordinary suffix depths (at most 31).
        const auto id = plan.size() + 32;
        const size_t i = cacheSlot(x, y, id);
        if (depths[i] == id && memo[i].a == x && memo[i].b == y)
            factor = memo[i].count;
        else {
            factor = calc();
            memo[i] = {x, y, factor};
            depths[i] = id;
        }
    } else
        factor = calc();
    if (!factor)
        return;
    if (d == n) {
        total += std::min(factor, cap - total);
        return;
    }
    const size_t before = total;
    extend(plan.first(n), d);
    const size_t added = total - before;
    total = added > (cap - before) / factor ? cap : before + added * factor;
}
// Under one frozen prefix, cache the sum of child degrees before
// path exclusions. The tag separates it from suffix and leaf counts.
inline void Probe::foldArm(std::span<const Step> plan, size_t d) {
    const auto &step = plan[d];
    const auto &child = plan.back();
    const uint u = path[step.back.front().parent];
    const size_t tag = d + 65;
    const size_t i = cacheSlot(u, u, tag);
    auto degree = [&](uint v) {
        size_t n = rows.range(v, child.label).size();
        for (uint p = head[v]; p != none; p = links[p].next)
            n += links[p].label == child.label;
        return n;
    };
    if (depths[i] != tag || memo[i].a != u) {
        auto list = rows.range(u, step.label);
        uint n = list.size();
        size_t sum = 0;
        for (uint w : list)
            sum += degree(w);
        for (uint p = head[u]; p != none; p = links[p].next)
            if (links[p].label == step.label) {
                ++n;
                sum += degree(links[p].to);
            }
        memo[i] = {u, n, sum};
        depths[i] = tag;
    }
    // Remove excluded intermediates first. Only eligible intermediates
    // are guaranteed to have every required child neighbour.
    size_t factor = memo[i].count;
    for (uint k : step.same)
        factor -= degree(path[k]);
    factor -= (memo[i].b - step.same.size()) * child.boundNeighbors;
    if (!factor)
        return;
    const size_t before = total;
    extend(plan.first(plan.size() - 1), d + 1);
    const size_t added = total - before;
    total = added > (cap - before) / factor ? cap : before + added * factor;
}
inline void Probe::extend(std::span<const Step> plan, size_t d) {
    if (work > allowance) [[unlikely]] {
        total = cap;
        return;
    }
    if (plan.back().factor_at == d && rows.grouped() && !rows.edge_labels)
        return factorLeaves(plan, d);
    const Step &step = plan[d];
    if (step.keyA && work >= 128) {
        if (step.keyA == Step::arm)
            return foldArm(plan, d);
        uint x = path[step.keyA], y = path[step.keyB];
        if (step.keyC) {
            const uint z = path[step.keyC];
            // Mix z into the low hash bits as well. Recovering z from
            // the high bits makes this XOR reversible, even for z == 0.
            x ^= z;
            x |= z << 21;
            y |= (z >> 11) << 21;
        }
        const size_t i = cacheSlot(x, y, d);
        if (depths[i] == d && memo[i].a == x && memo[i].b == y) {
            total += std::min(cap - total, memo[i].count);
            return;
        }
        const size_t before = total;
        expand(plan, d);
        // A capped traversal may have skipped siblings.
        if (total < cap) {
            memo[i] = {x, y, total - before};
            depths[i] = d;
        }
        return;
    }
    expand(plan, d);
}

// Three distinct labels. At most one role can coincide with an earlier
// vertex. Remove every completion using that vertex, consulting only the
// visible rows (including the frozen heads of a borrowed range).
inline size_t Probe::excluded(uint u, const Step &middle, const Step &last) const {
    const bool start = !middle.same.empty(), closed = last.back.size() == 2;
    const auto &blocked = start ? middle : last;
    const uint w = path[blocked.same.front()];
    if ((start || closed) && !has(u, w, 0, blocked.label))
        return 0;
    const uint label = start ? last.label : middle.label;
    if (start && !closed) {
        size_t degree = rows.neighbors(w, label).size();
        for (uint p = head[w]; p != none; p = links[p].next)
            degree += links[p].label == label;
        return degree;
    }
    uint v = w;
    if (rows.neighbors(v, label).size() < rows.neighbors(u, label).size())
        std::swap(u, v);
    size_t count = 0;
    for (uint x : rows.neighbors(u, label))
        count += has(v, x, 0, label);
    for (uint p = head[u]; p != none; p = links[p].next)
        if (links[p].label == label)
            count += has(v, links[p].to, 0, label);
    return count;
}

inline void Probe::expand(std::span<const Step> plan, size_t d) {
    if (model && model->dense && d <= 4 && d + 4 <= plan.size() &&
        (work >= 128 || rows.neighbors(path[plan[d].back.front().parent], plan[d].label).size() >= 6) &&
        joinWindow(plan, d))
        return;
    // The suffix key includes both bound endpoints (or fixed anchors).
    // All other prefix vertices excluded by the path join can only
    // conflict with a same-label vertex, already included in the key.
    if (tail && tail->start == d &&
        joinPath<true>(plan.size() - d, tail->labels, path[tail->left], path[tail->right], d))
        return;
    const Step &step = plan[d];
    if (step.summary && arms && d + 2 == plan.size()) {
        const uint u = path[step.back.front().parent];
        const auto slot = arms->slots[u];
        if (slot != Forest::none) {
            auto count = (borrower ? borrowedSums : sums.data())[slot + step.summary - 1];
            if (!step.same.empty() || !plan.back().same.empty())
                count -= excluded(u, step, plan.back());
            total += std::min<size_t>(cap - total, count);
            return;
        }
    }
    if (step.simple) {
        if (d + 1 == plan.size()) {
            total += std::min(leaf(step, d), cap - total);
            return;
        }
        const auto pivot = step.back.front();
        const uint u = path[pivot.parent];
        auto candidates = rows.range(u, step.label);
        work += 1 + candidates.size();
        // When every excluded leaf is already a required neighbour,
        // the remaining count needs only degrees and visible links.
        const auto &child = plan.back();
        if (step.finish && child.boundNeighbors == child.same.size() &&
            child.back.front().parent == d && child.label < rows.stride - 1) {
            auto add = [&](uint v) {
                for (uint k : step.same)
                    if (path[k] == v)
                        return;
                const auto off = rows.offsets + rows.stride * v + child.label;
                size_t count = off[1] - off[0];
                for (uint p = head[v]; p != none; p = links[p].next)
                    count += links[p].label == child.label;
                total += std::min(cap - total, count - child.boundNeighbors);
            };
            for (uint v : candidates) {
                add(v);
                if (total >= cap)
                    return;
            }
            for (uint p = head[u]; p != none; p = links[p].next) {
                if (links[p].label == step.label)
                    add(links[p].to);
                if (total >= cap)
                    return;
            }
            return;
        }
        scan<true>(plan, d, pivot, candidates, head[u]);
        return;
    }
    auto pivot = step.back.front();
    auto candidates = rows.candidates(path[pivot.parent], step.label, pivot.edge);
    if (candidates.empty() && head[path[pivot.parent]] == none)
        return;
    // Reuse both ranges when closing a cycle. On masked plans keep
    // the general scan for earlier steps so it can apply fits() and
    // donate work. Descendants can always donate independently.
    if (step.back.size() == 2 && (d + 2 >= plan.size() || !rows.masks) &&
        rows.grouped() && !rows.edge_labels) {
        uint u = path[pivot.parent], v = path[step.back[1].parent];
        auto other = rows.range(v, step.label);
        if (other.empty() && head[v] == none)
            return;
        if (other.size() < candidates.size()) {
            std::swap(u, v);
            std::swap(candidates, other);
        }
        work += 1 + candidates.size();
        auto present = [&](uint w) {
            if (other.size() >= 16 && work >= 128 && other.size() <= 32768)
                return inHub(v, w, step.label);
            if (other.size() <= 12 ? std::find(other.begin(), other.end(), w) != other.end()
                                   : std::binary_search(other.begin(), other.end(), w))
                return true;
            for (uint p = head[v]; p != none; p = links[p].next)
                if (links[p].to == w)
                    return true;
            return false;
        };
        auto visit = [&](uint w) {
            for (uint k : step.same)
                if (path[k] == w)
                    return;
            if (!present(w))
                return;
            if (d + 1 == plan.size())
                ++total;
            else {
                path[d] = w;
                extend(plan, d + 1);
            }
        };
        for (uint w : candidates) {
            visit(w);
            if (total >= cap)
                return;
        }
        for (uint p = head[u]; p != none; p = links[p].next) {
            if (links[p].label == step.label)
                visit(links[p].to);
            if (total >= cap)
                return;
        }
        return;
    }
    for (size_t i = 1; i < step.back.size(); ++i) {
        auto b = step.back[i];
        auto alt = rows.candidates(path[b.parent], step.label, b.edge);
        if (alt.empty() && head[path[b.parent]] == none)
            return;
        if (alt.size() < candidates.size()) {
            pivot = b;
            candidates = alt;
        }
    }
    if (d + 1 == plan.size() && step.back.size() == 1 && rows.grouped() && !rows.edge_labels) {
        total += std::min(leaf(step, d), cap - total);
        return;
    }
    work += 1 + candidates.size();
    scan(plan, d, pivot, candidates, head[path[pivot.parent]]);
}

template<bool Simple>
inline void Probe::scan(std::span<const Step> plan, size_t d, Required pivot,
          std::span<const uint> candidates, uint first) {
    const Step &step = plan[d];
    auto try_one = [&](uint v) {
        if (support && !(support[v] & step.role))
            return;
        if (!Simple && step.need && rows.masks && !fits(v, step.need))
            return;
        for (uint k : step.same)
            if (path[k] == v)
                return;
        if constexpr (!Simple) {
            for (auto b : step.back)
                if (b.parent != pivot.parent && !has(path[b.parent], v, b.edge, step.label))
                    return;
        }
        if (!Simple && d + 1 == plan.size())
            ++total;
        else {
            path[d] = v;
            if (Simple && step.finish)
                total += std::min(leaf(plan.back(), d + 1), cap - total);
            else
                extend(plan, d + 1);
        }
    };
    auto visit = [&](const uint &v) {
        if (Simple || (rows.edgeLabel(&v) == pivot.edge &&
            (rows.grouped() || rows.labels[v] == step.label)))
            try_one(v);
    };
    // A final child of this candidate will read its offsets and
    // delta head. Issue those loads while scanning the preceding batch.
#if defined(__GNUC__) || defined(__clang__)
    if constexpr (Simple) {
        if (step.finish && candidates.size() >= 16 && plan.back().back.front().parent == d) {
            while (candidates.size() >= 16) {
                for (uint w : candidates.subspan(8, 8)) {
                    __builtin_prefetch(rows.offsets + rows.stride * w);
                    __builtin_prefetch(head.address(w));
                }
                for (const uint &v : candidates.first(8)) {
                    visit(v);
                    if (total >= cap)
                        return;
                }
                candidates = candidates.subspan(8);
            }
        }
    }
#endif
    // Sample work below this prefix in batches. Leave cheap nodes
    // serial and keep incremental links exclusively on the owner.
    if (d + 2 < plan.size() && candidates.size() >= 12) {
        const size_t start = work, width = candidates.size();
        while (candidates.size() >= 12) {
            // Extrapolate only after a full sample, and only when a
            // helper is waiting. Keep small residuals on the owner.
            const size_t spent = work - start;
            if (spent >= (level ? 256u : 512u) &&
                (allowance == SIZE_MAX || (shareWinner && work <= allowance)) &&
                pool && pool->available.load(std::memory_order_relaxed) &&
                donate(plan, d, pivot, candidates, spent, width - candidates.size())) {
                if (total >= cap)
                    return;
                candidates = {};
                break;
            }
            for (const uint &v : candidates.first(8)) {
                visit(v);
                if (total >= cap)
                    return;
            }
            candidates = candidates.subspan(8);
        }
    }
    for (const uint &v : candidates) {
        visit(v);
        if (total >= cap)
            return;
    }
    for (uint p = first; p != none; p = links[p].next) {
        auto x = links[p];
        if (x.edge == pivot.edge && x.label == step.label)
            try_one(x.to);
        if (total >= cap)
            return;
    }
}

} // namespace paracosm::safe_update
