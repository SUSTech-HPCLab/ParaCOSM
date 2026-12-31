// Included in Quotient. Keep the original quotient for cheap joins.
// A failed blocked plan leaves the graph and replay snapshots untouched.
static bool worthBlocking(const EdgeRuns &types, size_t n, size_t vertices, size_t visits) {
    if (n < 8192 || n > (1u << 22) || vertices > (1u << 23) || std::popcount(types.all) > int(limit) ||
        !types.changing)
        return false;
    size_t immutable = 0;
    for (uint m = types.all; m; m &= m - 1) {
        auto &role = types.roles[std::countr_zero(m)];
        for (uint a = role.adjacent & m; a; a &= a - 1)
            immutable += !(types.changing & (1u << role.slot[std::countr_zero(a)]));
    }
    return immutable >= 2 && visits > n;
}

// Keep the distinct endpoint masks of actual changes, including
// direction. Equality constraints can make an otherwise live join
// constant. If the list grows too large, retain every changing slot.
struct Changes {
    struct Entry {
        uint left, right, slot;
        bool operator==(const Entry &) const = default;
    };
    std::vector<Entry> patterns;
    bool complete = true;
    void add(Entry p) {
        if (std::find(patterns.begin(), patterns.end(), p) != patterns.end())
            return;
        if (patterns.size() >= 256)
            complete = false;
        else
            patterns.push_back(p);
    }
    void collect(const View &rows, const Delta &delta, size_t n, size_t threads) {
#pragma omp parallel num_threads(threads)
        {
            Changes local;
#pragma omp for schedule(static)
            for (size_t k = 0; k < 2 * n; ++k) {
                if (!local.complete)
                    continue;
                const auto &e = delta.links[k];
                const uint x = delta.links[k ^ 1].to, y = e.to;
                if (rows.masks[x] && rows.masks[y])
                    local.add({rows.masks[x], rows.masks[y], rows.slot(x, y, e.edge)});
            }
#pragma omp critical(block_patterns)
            {
                complete &= local.complete;
                for (auto p : local.patterns)
                    add(p);
            }
        }
    }
    uint active(const Tree &t, const EdgeRuns &types) const {
        uint mask = 0;
        for (uint i = 0; i < t.size; ++i) {
            for (uint m = t.adjacent[i] & ((1u << i) - 1); m; m &= m - 1) {
                uint j = std::countr_zero(m), slot = t.edge(i, j);
                if (!(types.changing & (1u << slot)))
                    continue;
                uint a = t.nodes[i].roles, b = t.nodes[j].roles;
                if (!complete || std::any_of(patterns.begin(), patterns.end(), [&](Entry p) {
                        return p.slot == slot && (p.left & a) == a && (p.right & b) == b;
                    }))
                    mask |= (1u << i) | (1u << j);
            }
        }
        return mask;
    }
};

bool prepareBlocks(const Rows &input, const Delta &delta, size_t n, size_t threads,
                   size_t arena = size_t{2} << 30) {
    const auto start = omp_get_wtime();
    const View rows(input, nullptr);
    const auto &types = *rows.runs;
    bindings.emplace_back();
    buildColumns(rows, delta, types.all, threads);
    Tree tree;
    Classes classes(types, columns, types.all);
    raw = true;
    if (!enumerate(types, tree, types.all, classes) || terms.empty())
        return false;
    raw = false;
    mergeEquivalent(types.all);
    if (!fits(terms.back()))
        return false;
    Changes changes;
    changes.collect(rows, delta, n, threads);
    std::erase_if(terms, [&](const Tree &t) { return !t.sign || !changes.active(t, types); });
    std::vector<uint> moving;
    for (const auto &t : terms)
        moving.push_back(changes.active(t, types));
    auto pending = std::move(terms);
    terms.clear();
    const size_t count = pending.size();
    std::vector<size_t> pairs(count), tiles(count), nodes(count), saved(count), used(count);
    // Schedule producers before consumers. Each retained factor
    // is charged once. No mutable replay state crosses this barrier.
    std::vector<size_t> order, consumers, source(count, count);
    std::vector<uint> boundary(count);
    std::map<std::vector<uint>, size_t> producers;
    for (size_t k = 0; k < count; ++k) {
        Eliminate probe{*this, rows, pending[k], 0, 0, moving[k]};
        const auto key = probe.signature();
        if (key.empty() || producers.emplace(key, k).second)
            order.push_back(k);
        else {
            source[k] = producers.at(key);
            boundary[k] = key.front();
            consumers.push_back(k);
        }
    }
    const size_t ready = order.size();
    order.insert(order.end(), consumers.begin(), consumers.end());
    reusedFactors = consumers.size();
    std::atomic_bool failed{false};
    // A wave limits simultaneously live fill matrices. Within it
    // all workers can take independent output blocks.
    constexpr size_t wave = 4;
    size_t retained = 0;
#pragma omp parallel num_threads(threads)
#pragma omp single
    for (size_t first = 0; first < count && !failed;) {
        const size_t end = std::min(first + wave, first < ready ? ready : count);
        const size_t bytes = (arena - retained) / (end - first);
#pragma omp taskloop grainsize(1)                                                                            \
    shared(failed, pending, order, boundary, source, pairs, tiles, nodes, rows, moving, saved, used)
        for (size_t j = first; j < end; ++j) {
            const size_t k = order[j];
            const Node *cached = nullptr;
            if (source[k] != count) {
                for (const auto &node : pending[source[k]].nodes)
                    if (node.roles == boundary[k])
                        cached = &node;
                if (!cached)
                    failed = true;
            }
            Eliminate reduce{*this, rows, pending[k], bytes, bytes, moving[k]};
            if (!reduce.run(cached))
                failed = true;
            pairs[k] = reduce.pairs;
            tiles[k] = reduce.tiles;
            nodes[k] = reduce.reduced;
            saved[k] = reduce.retained;
            used[k] = bytes - reduce.lowWater;
        }
        if (failed)
            break;
        size_t peak = retained;
        for (size_t j = first; j < end; ++j) {
            const size_t k = order[j];
            peak += used[k];
            for (uint i = 0; i < pending[k].size; ++i) {
                const auto &node = pending[k].nodes[i];
                if (node.factor && node.roles != boundary[k])
                    retained += node.factor->size() * sizeof(Wide);
                bridges += bool(node.bridge);
            }
            retained += saved[k];
            blocks += tiles[k];
            fillPairs += pairs[k];
            eliminated += nodes[k];
        }
        workspace = std::max(peak, workspace);
        first = end;
    }
    if (failed || !eliminated)
        return false;
    terms = std::move(pending);
    const auto middle = omp_get_wtime();
    blockMs = (middle - start) * 1000;
    if (!finish(rows, delta, n, threads))
        return false;
    supportMs = (omp_get_wtime() - middle) * 1000;
    return true;
}
