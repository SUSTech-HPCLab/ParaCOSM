// Included by probe.hpp. Use only grouped rows with unlabelled edges.
namespace paracosm::safe_update {

inline bool Probe::joinWindow(std::span<const Step> plan, size_t d) {
    if (!window)
        window.reset(new JoinWindow);
    auto &w = *window;
    w.n = plan.size() - d;
    JoinWindow::Choices input{};
    auto visit = [&](uint x, uint label, auto emit) {
        for (uint y : rows.neighbors(x, label))
            if (!emit(y))
                return false;
        for (uint p = head[x]; p != none; p = links[p].next)
            if (links[p].label == label && !emit(links[p].to))
                return false;
        return true;
    };
    for (uint i = 0; i < w.n; ++i) {
        const auto &s = plan[d + i];
        auto &a = w.layers[i];
        a.domain.clear();
        a.next = 0;
        uint pivot = s.back.front().parent;
        for (auto b : s.back)
            if (b.parent < d && (pivot >= d || rows.neighbors(path[b.parent], s.label).size() <
                                    rows.neighbors(path[pivot], s.label).size()))
                pivot = b.parent;
        auto insert = [&](uint v) {
            if (support && !(support[v] & s.role))
                return true;
            for (uint j : s.same)
                if (j < d && path[j] == v)
                    return true;
            for (auto b : s.back)
                if (b.parent < d && b.parent != pivot && !has(path[b.parent], v, 0, s.label))
                    return true;
            if (a.domain.n == JoinWindow::limit)
                return false;
            a.domain.add(v);
            return true;
        };
        if (pivot < d) {
            if (!visit(path[pivot], s.label, insert))
                return false;
        } else {
            // A parent is still free. Take the union of its visible rows.
            auto &domain = w.layers[pivot - d].domain;
            for (uint k = 0; k < domain.n; ++k)
                if (!visit(domain.values[k], s.label, insert))
                    return false;
        }
        if (!a.domain.n)
            return true;
        input.live[i] = ~uint64_t{0} >> (64 - a.domain.n);
    }
    for (uint j = 1; j < w.n; ++j) {
        const auto &step = plan[d + j];
        const auto &domain = w.layers[j].domain;
        for (uint i = 0; i < j; ++i) {
            auto &a = w.layers[i];
            bool edge = std::any_of(step.back.begin(), step.back.end(),
                                    [&](auto b) { return b.parent == d + i; });
            if (!edge && plan[d + i].label != step.label)
                continue;
            a.next |= 1u << j;
            for (uint k = 0; k < a.domain.n; ++k) {
                uint v = a.domain.values[k];
                auto &bits = a.rows[k][j];
                if (!edge) {
                    bits = ~domain.lookup(v);
                    continue;
                }
                bits = 0;
                if (rows.neighbors(v, step.label).size() > domain.n * 4) {
                    for (uint b = 0; b < domain.n; ++b)
                        if (has(v, domain.values[b], 0, step.label))
                            bits |= uint64_t{1} << b;
                } else {
                    visit(v, step.label, [&](uint u) {
                        bits |= domain.lookup(u);
                        return true;
                    });
                }
                if (plan[d + i].label == step.label)
                    bits &= ~domain.lookup(v);
            }
        }
    }
    w.fuel = 1u << 19;
    auto value = w.solve(input, 0);
    if (!w.fuel)
        return false;
    // At most 64^8 completions in a window. Only commit a complete join.
    ++joins;
    total += std::min<size_t>(cap - total, value);
    return true;
}

} // namespace paracosm::safe_update
