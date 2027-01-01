// Included inside Quotient.
// Compare time saved on replay against the extra column scans,
// snapshot loads and reduction traffic for each additional slice.
// Costs are in approximate sequential word visits. This is only a
// scheduling hint: a task always owns the entire assigned interval.
struct Estimate {
    size_t restore = 0, replay = 0, width = 1;
    // A high-fanout update makes random parent probes. The restoration
    // estimate mostly counts consecutive words. Credit half of a 64-byte
    // cache line per probe only for replay-dominated forests.
    bool scattered(size_t n) const { return replay >= n * 48 && replay >= 2 * restore; }
    size_t slices(size_t maxParts, size_t updates, size_t occupied) const {
        // Shared bandwidth becomes more expensive when independent
        // tasks already keep the team busy.
        const size_t startup = restore + updates / 2; // extra partial result
        size_t best = 1;
        for (size_t p = 2; p <= maxParts; ++p) {
            const size_t saved = replay / (p - 1) - replay / p;
            if (saved * (scattered(updates) ? 8 : 1) < startup * (1 + occupied / 8))
                break;
            best = p;
        }
        return best;
    }
};

Estimate estimate(const Tree &tree, const View &rows, const Delta &delta, size_t n) const {
    Estimate cost;
    const auto &types = *rows.runs;
    if (tree.replay || (tree.core && !tree.folded))
        cost.restore += delta.sparse ? 2 * n + 1 : rows.vertices;
    for (uint i = 0; i < tree.size; ++i) {
        const auto &node = tree.nodes[i];
        if ((tree.folded >> i) & 1u)
            continue;
        const auto &col = columns[node.column];
        if (node.leaf != UINT32_MAX) {
            if (types.changing & (1u << node.up))
                cost.restore += 2 * leaves[node.leaf].base.size();
            continue;
        }
        // A gate initializes a mask column. Each non-leaf child
        // has a distinct wide accumulator on its parent's domain.
        cost.restore += col.vertices.size() * (1 + (node.required != 0));
        if (node.parent != limit) {
            cost.restore += 4 * columns[tree.nodes[node.parent].column].vertices.size();
            if (tree.live & (1u << i))
                cost.width = std::max<size_t>(cost.width, col.maximum[node.up]);
        }
    }
    if (tree.core) {
        // A large mutable child can dominate even a fully occupied
        // wave. Keep its additional parallelism on weighted cycles.
        cost.replay = n * cost.width;
        return cost;
    }
    // Sample projected insertions to estimate propagation depth
    // and fanout on the old parent rows.
    const size_t samples = std::min<size_t>(512, n);
    size_t visits = 0;
    for (size_t s = 0; s < samples; ++s) {
        auto *pair = delta.links.get() + 2 * (s * n / samples);
        uint slot = rows.slot(pair[0].to, pair[1].to, pair->edge);
        visits += 2;
        for (uint dir = 0; dir < 2; ++dir) {
            uint x = pair[dir].to, y = pair[1 - dir].to;
            auto mask = rows.masks[x];
            if (!mask || !rows.masks[y])
                continue;
            for (uint i = 0; i < tree.size; ++i) {
                const auto &node = tree.nodes[i];
                if ((mask & node.roles) != node.roles)
                    continue;
                bool gate = false;
                for (uint m = node.required & rows.masks[y]; m; m &= m - 1)
                    gate |= node.slot[std::countr_zero(m)] == slot;
                if (gate || (node.up == slot && node.parent != limit &&
                             (rows.masks[y] & tree.nodes[node.parent].roles) == tree.nodes[node.parent].roles)) {
                    const auto &parent = gate ? node : tree.nodes[node.parent];
                    uint v = gate ? x : y;
                    visits += 4 + std::popcount(parent.children);
                    // Follow one representative neighbour at each
                    // remaining level and extrapolate its siblings.
                    // Saturate the estimate, never the real traversal.
                    size_t paths = 1;
                    const Node *at = &parent;
                    for (uint d = 0; at->parent != limit; ++d) {
                        auto list = rows.neighbors(v, at->up);
                        if (list.empty())
                            break;
                        paths = std::min<size_t>(32768, paths * list.size());
                        visits += 4 * paths;
                        if (paths == 32768)
                            break;
                        v = list[(s * 131 + d * 17 + i) % list.size()];
                        at = &tree.nodes[at->parent];
                    }
                }
            }
        }
    }
    cost.replay = visits * n / samples;
    return cost;
}

// Any ordering gives an upper bound: after binding a neighbor,
// its maximum typed degree also bounds this domain. Try different
// starts for long cycles and take any certified non-overflowing one.
bool fits(const Tree &tree) const {
    const uint all = (1u << tree.size) - 1;
    for (uint start = 0; start < tree.size; ++start) {
        Wide bound = bindings.size();
        uint done = 0;
        while (done != all) {
            size_t choices = SIZE_MAX;
            uint next = 0;
            for (uint m = done ? all ^ done : 1u << start; m; m &= m - 1) {
                uint i = std::countr_zero(m);
                size_t width = columns[tree.nodes[i].column].vertices.size();
                for (uint a = tree.adjacent[i] & done; a; a &= a - 1) {
                    uint p = std::countr_zero(a);
                    const auto &col = columns[tree.nodes[p].column];
                    width = std::min<size_t>(width, col.maximum[tree.edge(i, p)]);
                }
                if (width < choices) {
                    choices = width;
                    next = i;
                }
            }
            if (__builtin_mul_overflow(bound, Wide(choices), &bound))
                break;
            done |= 1u << next;
        }
        if (done == all)
            return true;
    }
    return false;
}
