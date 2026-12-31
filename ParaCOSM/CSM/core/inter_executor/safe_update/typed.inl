// Included by probe.hpp after the complete Probe declaration.
namespace paracosm::safe_update {

// With a single vertex label, degree skew is mostly determined
// by edge type. Choose the narrowest visible typed list at each
// prefix rather than expanding a hub in a fixed plan order.
inline uint Probe::degree(uint v, uint slot) const {
    auto n = rows.neighbors(v, slot).size();
    if (!(rows.runs->changing & (1u << slot)))
        return n;
    const auto edge = rows.runs->edge[slot];
    for (uint p = head[v]; p != none; p = runs[p].next)
        if (links[p].edge == edge)
            n += runs[p].count;
    return n;
}
inline bool Probe::adjacent(uint u, uint v, uint slot) const {
    if (degree(u, slot) > degree(v, slot))
        std::swap(u, v);
    return across(u, v, slot);
}
// Only the current prefix contributes edges. If this type is absent
// from the insertion stream, the static interval is the whole row.
inline bool Probe::across(uint u, uint v, uint slot) const {
    auto list = rows.neighbors(u, slot);
    if (list.size() <= 12 ? std::find(list.begin(), list.end(), v) != list.end()
                          : std::binary_search(list.begin(), list.end(), v))
        return true;
    if (rows.runs->changing & (1u << slot)) {
        const auto edge = rows.runs->edge[slot];
        for (uint p = head[u]; p != none;) {
            if (links[p].edge != edge)
                p = runs[p].next;
            else if (links[p].to == v)
                return true;
            else
                p = links[p].next;
        }
    }
    return false;
}

// Step masks are in query vertex space, as is path[] on both
// kernels. The chosen static order always extends a connected prefix.
inline bool Probe::ordered(const EdgeRuns::BoundStep *step, uint &budget) {
    const auto &types = *rows.runs;
    const uint role = step->role;
    const auto &r = types.roles[role];
    if (!step->parents)
        return false;
    auto parent = std::countr_zero(step->parents);
    const auto otherParents = step->parents & (step->parents - 1);
    auto width = degree(path[parent], r.slot[parent]);
    for (uint mask = otherParents; mask; mask &= mask - 1) {
        const auto i = std::countr_zero(mask);
        const auto n = degree(path[i], r.slot[i]);
        if (n < width) {
            parent = i;
            width = n;
        }
    }
    if (!width)
        return true;
    const uint u = path[parent], slot = r.slot[parent];
    const uint other = step->parents & ~(1u << parent);
    const uint distinct = step->exclude & ~(1u << parent);
    if (step->last && !other) {
        for (uint bits = distinct; bits; bits &= bits - 1)
            width -= adjacent(u, path[std::countr_zero(bits)], slot);
        total += std::min<size_t>(cap - total, width);
        return true;
    }
    // Bound enumerated candidates. The degree-only leaf costs
    // no enumeration and is deliberately outside this budget.
    if (width > budget)
        return false;
    budget -= width;
    auto visit = [&](uint v) {
        if (!(rows.masks[v] & (1u << role)))
            return true;
        for (uint bits = distinct; bits; bits &= bits - 1)
            if (path[std::countr_zero(bits)] == v)
                return true;
        for (uint bits = other; bits; bits &= bits - 1) {
            auto i = std::countr_zero(bits);
            if (!adjacent(path[i], v, r.slot[i]))
                return true;
        }
        if (step->last) {
            ++total;
            return true;
        }
        path[role] = v;
        return ordered(step + 1, budget);
    };
    for (uint v : rows.neighbors(u, slot)) {
        if (!visit(v))
            return false;
        if (total >= cap)
            return true;
    }
    if (types.changing & (1u << slot)) {
        for (uint p = head[u]; p != none;) {
            if (links[p].edge != types.edge[slot]) {
                p = runs[p].next;
                continue;
            }
            if (!visit(links[p].to))
                return false;
            if (total >= cap)
                return true;
            p = links[p].next;
        }
    }
    return true;
}

template<bool sample>
inline void Probe::typedDfs(uint32_t bound, uint32_t pending) {
    if constexpr (sample)
        if (++work > allowance)
            return;
    const auto &types = *rows.runs;
    if (!weighted.empty() && finishWeighted(bound, pending))
        return;
    // Residual components can multiply when neither an edge nor
    // a possible injectivity conflict connects their domains.
    if (std::popcount(pending) > 2) {
        uint part = 0, todo = pending & (0u - pending);
        while (todo) {
            const uint i = std::countr_zero(todo);
            part |= 1u << i;
            todo |= (types.roles[i].adjacent | types.conflict[i]) & pending;
            todo &= ~part;
        }
        if (part != pending) {
            const auto before = total;
            typedDfs<sample>(bound, part);
            const auto factor = total - before;
            if (!factor)
                return;
            total = before;
            typedDfs<sample>(bound, pending ^ part);
            const auto added = total - before;
            total = added > (cap - before) / factor ? cap : before + added * factor;
            return;
        }
    }
    if (index && foldTerminal(bound, pending))
        return;
    uint best = none, pivot = 0, role = 0, slot = 0;
    for (uint mask = bound; mask; mask &= mask - 1) {
        uint i = std::countr_zero(mask);
        const auto &a = types.roles[i];
        for (uint todo = a.adjacent & pending; todo; todo &= todo - 1) {
            const uint j = std::countr_zero(todo);
            const auto n = degree(path[i], a.slot[j]);
            if (!n)
                return;
            // Identical pendant siblings use a falling factorial.
            // Only factor if no other pending role can take a
            // sibling candidate, even in the full graph.
            const uint siblings = types.siblings[j] & pending;
            if (siblings && !(types.conflict[j] & (pending ^ siblings))) {
                size_t available = n;
                for (uint m = bound & types.conflict[j] & ~(1u << i); m; m &= m - 1)
                    available -= adjacent(path[i], path[std::countr_zero(m)], a.slot[j]);
                if (available < unsigned(std::popcount(siblings)))
                    return;
                size_t factor = 1;
                for (uint m = siblings; m && factor < cap; m &= m - 1) {
                    factor = factor > cap / available ? cap : factor * available;
                    --available;
                }
                if (pending == siblings) {
                    total += std::min(cap - total, factor);
                    return;
                }
                const auto before = total;
                typedDfs<sample>(bound, pending ^ siblings);
                const auto added = total - before;
                total = added > (cap - before) / factor ? cap : before + added * factor;
                return;
            }
            // Delay non-factorable leaves until the connected core
            // is bound. They cannot expose another internal vertex.
            if (siblings && (types.internal & pending))
                continue;
            if (n < best) {
                best = n;
                pivot = i;
                role = j;
                slot = a.slot[j];
            }
        }
    }
    // A tiny role need not touch the bound prefix yet. Its incident
    // edges are checked here or when the other endpoint is bound.
    bool direct = false;
    if (index && best > 16) {
        for (uint m = pending & index->small & types.internal; m; m &= m - 1) {
            const uint i = std::countr_zero(m);
            if (index->domains[i].size() < best) {
                best = index->domains[i].size();
                role = i;
                direct = true;
            }
        }
    }
    const uint u = path[pivot];
    const auto &r = types.roles[role];
    const auto other = r.adjacent & bound & (direct ? ~0u : ~(1u << pivot));
    const auto remaining = pending ^ (1u << role);
    if (!direct && !remaining && !other) {
        for (uint mask = bound & types.conflict[role] & ~(1u << pivot); mask; mask &= mask - 1)
            best -= adjacent(u, path[std::countr_zero(mask)], slot);
        total += std::min<size_t>(cap - total, best);
        return;
    }
    if constexpr (sample) {
        work += best;
        if (work > allowance)
            return;
    }
    auto visit = [&](uint v) {
        if (!(rows.masks[v] & (1u << role)))
            return;
        for (uint mask = bound & types.conflict[role]; mask; mask &= mask - 1)
            if (path[std::countr_zero(mask)] == v)
                return;
        for (uint mask = other; mask; mask &= mask - 1) {
            const auto j = std::countr_zero(mask);
            if (!adjacent(path[j], v, r.slot[j]))
                return;
        }
        if (!remaining)
            ++total;
        else {
            path[role] = v;
            typedDfs<sample>(bound | (1u << role), remaining);
        }
    };
    if (direct) {
        for (uint v : index->domains[role]) {
            visit(v);
            if (total >= cap || (sample && work > allowance))
                return;
        }
        return;
    }
    for (uint v : rows.neighbors(u, slot)) {
        visit(v);
        if (total >= cap || (sample && work > allowance))
            return;
    }
    if (!(types.changing & (1u << slot)))
        return;
    for (uint p = head[u]; p != none;) {
        if (links[p].edge == types.edge[slot]) {
            visit(links[p].to);
            if (total >= cap || (sample && work > allowance))
                return;
            p = links[p].next;
        } else
            p = runs[p].next;
    }
}
inline size_t Probe::typedSearch(const InsertUnit &e) {
    total = 0;
    const auto &types = *rows.runs;
    for (size_t i = 0; i < types.anchors.size(); ++i) {
        auto [a, b] = types.anchors[i];
        if (types.edge[types.roles[a].slot[b]] != e.label)
            continue;
        for (int flip = 0; flip < 2 && total < cap; ++flip) {
            path[a] = flip ? e.id2 : e.id1;
            path[b] = flip ? e.id1 : e.id2;
            const auto bound = (1u << a) | (1u << b);
            if (!(rows.masks[path[a]] & (1u << a)) || !(rows.masks[path[b]] & (1u << b)))
                continue;
            trials[i].paired(total, cap, [&](bool fixed, bool) {
                if (fixed) {
                    uint budget = 8192;
                    return ordered(types.compiled[i].data(), budget);
                }
                typedDfs(bound, types.all ^ bound);
                return true;
            });
        }
    }
    return total;
}

} // namespace paracosm::safe_update
