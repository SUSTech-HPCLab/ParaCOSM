// Included in Quotient. Last resort for typed cores whose *full*
// tuple list would dwarf their intermediate projections.
struct Messages {
    // A row is an additive change to a partial count. Output slot zero
    // initializes the aggregate. Other slots follow the accepted stream.
    // No visibility attributes are added to the graph or its adjacency.
    using Key = std::array<uint, 4>;
    // Keep the row naturally 8-byte aligned on large intermediate lists.
    // Arithmetic in the unsigned 128-bit ring allows cancellation in
    // signed Mobius sums. fits() bounds the final nonnegative answer.
    struct Pulse {
        Key key;
        uint slot;
        uint64_t lo, hi;
        Wide mass() const { return Wide(hi) << 64 | lo; }
        void set(Wide x) {
            lo = uint64_t(x);
            hi = uint64_t(x >> 64);
        }
    };
    using Part = std::vector<Pulse>;
    // Signed bucket counts estimate join size. Collisions can change the
    // contraction order only. Joins still compare every projected column.
    struct Factor {
        uint mask;
        using RowsByShard = std::vector<Part>;
        std::shared_ptr<RowsByShard> storage = std::make_shared<RowsByShard>();
        const RowsByShard &parts() const { return *storage; }
        RowsByShard &parts() { return *storage; }
        size_t size = 0;
        static constexpr size_t width = 8192;
        using Sketch = std::array<int, width>;
        std::vector<Sketch> samples;
        double estimate(uint bit, const Factor &b) const {
            const auto &x = samples[axis(mask, bit)], &y = b.samples[axis(b.mask, bit)];
            double sum = 0;
            for (size_t k = 0; k < width; ++k)
                sum += double(x[k]) * y[k];
            return std::max(0., sum);
        }
        explicit Factor(uint mask) : mask(mask) {}
        void measure(size_t team) {
            const uint cols = std::popcount(mask);
            samples.resize(cols);
#pragma omp parallel num_threads(team)
            {
                std::vector<Sketch> local(cols);
#pragma omp for schedule(dynamic, 1)
                for (size_t i = 0; i < parts().size(); ++i)
                    for (const auto &e : parts()[i])
                        for (uint k = 0; k < cols; ++k) {
                            uint h = hash(e.key[k]);
                            local[k][h % width] += (h >> 31) ? 1 : -1;
                        }
#pragma omp critical(estimate_factors)
                for (uint k = 0; k < cols; ++k)
                    for (size_t j = 0; j < width; ++j)
                        samples[k][j] += local[k][j];
            }
            size = 0;
            for (const auto &p : parts())
                size += p.size();
        }
    };
    // Equality terms frequently reuse the same projection of an input.
    // A group's cache holds only immutable base and change rows. Different
    // role numbers can reuse a projection with identical domains and axes.
    struct Cache {
        std::map<Key, Factor> seeds;
        size_t bytes = 0;
    };
    Cache &cache;
    const Quotient &plan;
    const View &rows;
    const Delta &delta;
    const Tree &tree;
    const size_t n, team;
    std::atomic_bool &stop;
    static constexpr size_t maxRows = 1u << 25;
    static constexpr uint shards = 256;
    static uint axis(uint mask, uint bit) { return std::popcount(mask & (bit - 1)); }
    static uint hash(uint x) {
        x ^= x >> 16;
        x *= 0x7feb352du;
        x ^= x >> 15;
        x *= 0x846ca68bu;
        return x ^ (x >> 16);
    }
    static uint bucket(const Key &k) { return hash(k[0] ^ k[1] * 31u ^ k[2] * 1009u ^ k[3] * 65537u) % shards; }

    // A fixed projection, compiled once per side and join.
    struct Project {
        uint count = 0, from[4]{}, to[4]{};
        Project(uint source, uint dest) {
            for (uint m = source & dest; m; m &= m - 1) {
                from[count] = axis(source, m & -m);
                to[count++] = axis(dest, m & -m);
            }
        }
        void copy(Key &dst, const Key &src) const {
            for (uint i = 0; i < count; ++i)
                dst[to[i]] = src[from[i]];
        }
        Key operator()(const Key &src) const {
            Key dst{};
            copy(dst, src);
            return dst;
        }
    };

    // Start from typed base rows, then route both orientations of the
    // insertions. Candidate masks only reject impossible assignments.
    bool seed(Factor &f, uint a, uint b) const {
        const uint l = tree.nodes[a].roles, r = tree.nodes[b].roles;
        const uint code = tree.edge(a, b);
        const auto &vertices = plan.columns[tree.nodes[a].column].vertices;
        const Project project((1u << a) | (1u << b), f.mask);
        auto normalize = [&](uint role) {
            const auto &node = tree.nodes[role];
            const auto &col = plan.columns[node.column];
            return node.roles & ~col.common ? node.roles : 1u << node.column;
        };
        const uint axes = ((f.mask >> a) & 1) | (((f.mask >> b) & 1) << 1);
        const Key key{normalize(a), normalize(b), code, axes};
        if (auto it = cache.seeds.find(key); it != cache.seeds.end()) {
            uint mask = f.mask;
            f = it->second;
            f.mask = mask;
            return true;
        }
        f.parts().resize(team);
        std::atomic_size_t total{0};
        std::atomic_bool over{false};
#pragma omp parallel num_threads(team)
        {
            auto &out = f.parts()[omp_get_thread_num()];
            auto add = [&](uint x, uint y, uint slot) {
                if ((rows.masks[y] & r) != r || over.load(std::memory_order_relaxed))
                    return;
                if (!(out.size() % 4096) && total.fetch_add(4096) >= maxRows) {
                    over = true;
                    return;
                }
                out.push_back({project({x, y}), slot, 1, 0});
            };
#pragma omp for schedule(static)
            for (size_t i = 0; i < vertices.size(); ++i) {
                const uint x = vertices[i];
                if ((rows.masks[x] & l) == l)
                    for (uint y : rows.neighbors(x, code))
                        add(x, y, 0);
            }
#pragma omp for schedule(static)
            for (size_t i = 0; i < 2 * n; ++i) {
                const auto &e = delta.links[i];
                const uint x = delta.links[i ^ 1].to;
                if ((rows.masks[x] & l) == l && rows.slot(x, e.to, e.edge) == code)
                    add(x, e.to, 1 + i / 2);
            }
        }
        if (over || stop)
            return false;
        f.measure(team);
        size_t bytes = sizeof(Factor::Sketch) * f.samples.size();
        for (const auto &part : f.parts())
            bytes += sizeof(Pulse) * part.capacity();
        if (cache.bytes + bytes <= size_t(512) << 20) {
            cache.bytes += bytes;
            cache.seeds.emplace(key, f);
        }
        return true;
    }

    struct Ref {
        Key join;
        uint slot;
        const Pulse *p;
        bool operator<(const Ref &b) const { return join < b.join || (join == b.join && slot < b.slot); }
    };
    using Bin = std::vector<Ref>;
    using Table = std::array<Bin, shards>;
    void scatter(const Factor &f, uint common, std::vector<Table> &bins) const {
        const Project key(f.mask, common);
#pragma omp parallel for num_threads(team) schedule(dynamic, 1)
        for (size_t i = 0; i < f.parts().size(); ++i) {
            auto &local = bins[omp_get_thread_num()];
            for (auto &p : f.parts()[i]) {
                Key k = key(p.key);
                local[bucket(k)].push_back({k, p.slot, &p});
            }
        }
    }
    static Bin gather(std::vector<Table> &bins, uint id) {
        size_t m = 0;
        for (auto &b : bins)
            m += b[id].size();
        Bin result;
        result.reserve(m);
        for (auto &b : bins) {
            result.insert(result.end(), b[id].begin(), b[id].end());
            Bin().swap(b[id]);
        }
        std::sort(result.begin(), result.end());
        return result;
    }

    // Sum contributions with the same boundary assignment and output slot.
    void compact(Factor &f) const {
        std::vector<std::array<Part, shards>> bins(team);
#pragma omp parallel for num_threads(team) schedule(dynamic, 1)
        for (size_t i = 0; i < f.parts().size(); ++i) {
            auto &local = bins[omp_get_thread_num()];
            for (auto &p : f.parts()[i])
                local[(bucket(p.key) ^ hash(p.slot)) % shards].push_back(p);
            Part().swap(f.parts()[i]);
        }
        f.parts().resize(shards);
#pragma omp parallel for num_threads(team) schedule(dynamic, 1)
        for (uint s = 0; s < shards; ++s) {
            auto &out = f.parts()[s];
            size_t size = 0;
            for (auto &b : bins)
                size += b[s].size();
            out.reserve(size);
            for (auto &b : bins) {
                out.insert(out.end(), b[s].begin(), b[s].end());
                Part().swap(b[s]);
            }
            std::sort(out.begin(), out.end(),
                      [](auto &a, auto &b) { return a.slot == b.slot ? a.key < b.key : a.slot < b.slot; });
            size_t end = 0;
            for (auto &v : out) {
                if (end && out[end - 1].slot == v.slot && out[end - 1].key == v.key)
                    out[end - 1].set(out[end - 1].mass() + v.mass());
                else
                    out[end++] = v;
            }
            out.resize(end);
            if (2 * end < size)
                out.shrink_to_fit();
        }
    }
    // Equal join keys belong to one worker. Process one side's changes
    // first on a tie, so a product of simultaneous increments appears once.
    bool product(const Factor &a, const Factor &b, Factor &c, const std::vector<Factor> &all) const {
        uint common = a.mask & b.mask;
        uint filterMask = 0;
        const Factor *guard = nullptr;
        for (const auto &f : all) {
            uint check = f.mask & c.mask;
            if ((check & ~a.mask) && (check & ~b.mask) && (!guard || f.size < guard->size)) {
                filterMask = check;
                guard = &f;
            }
        }
        std::vector<uint8_t> bloom;
        auto index = [](const Key &k) {
            return hash(k[0] + hash(k[1] + hash(k[2] + hash(k[3])))) & ((1u << 25) - 1);
        };
        Project probe(c.mask, filterMask);
        if (guard && guard->size < 4096)
            guard = nullptr;
        // Use the union for negative filtering only. A false positive
        // still has to pass the exact join with the guard at its own slot.
        if (guard) {
            bloom.resize(1u << 25);
            Project source(guard->mask, filterMask);
            for (const auto &part : guard->parts())
                for (const auto &p : part)
                    bloom[index(source(p.key))] = 1;
        }
        std::vector<Table> left(team), right(team);
        scatter(a, common, left);
        scatter(b, common, right);
        c.parts().resize(shards);
        const Project x(a.mask, c.mask), y(b.mask, c.mask);
        const bool scalarA = !(a.mask & c.mask & ~common);
        const bool scalarB = !(b.mask & c.mask & ~common);
        std::atomic_size_t cost{0};
        std::atomic_bool over{false};
#pragma omp parallel for schedule(dynamic, 1) num_threads(team)
        for (uint s = 0; s < shards; ++s) {
            if (over || stop)
                continue;
            auto l = gather(left, s), r = gather(right, s);
            auto &out = c.parts()[s];
            size_t i = 0, j = 0;
            while (i < l.size() && j < r.size() && !over && !stop) {
                if (l[i].join < r[j].join) {
                    ++i;
                    continue;
                }
                if (r[j].join < l[i].join) {
                    ++j;
                    continue;
                }
                const auto key = l[i].join;
                size_t u = i, v = j;
                Wide aMass = 0, bMass = 0;
                auto emit = [&](const Pulse &one, const Pulse &two, uint slot, Wide weight) {
                    Key k = x(one.key);
                    y.copy(k, two.key);
                    if (guard && !bloom[index(probe(k))])
                        return;
                    if (!out.empty() && out.back().slot == slot && out.back().key == k) {
                        out.back().set(out.back().mass() + weight);
                        return;
                    }
                    if (!(out.size() % 4096) && cost.fetch_add(4096) >= maxRows) {
                        over = true;
                        return;
                    }
                    out.push_back({k, slot, uint64_t(weight), uint64_t(weight >> 64)});
                };
                while (!over && !stop) {
                    const bool hasA = i < l.size() && l[i].join == key;
                    const bool hasB = j < r.size() && r[j].join == key;
                    if (!hasA && !hasB)
                        break;
                    if (hasA && (!hasB || l[i].slot <= r[j].slot)) {
                        auto p = *l[i++].p;
                        if (scalarA) {
                            while (i < l.size() && l[i].join == key && l[i].slot == p.slot)
                                p.set(p.mass() + l[i++].p->mass());
                        }
                        if (scalarB) {
                            if (bMass)
                                emit(p, *r[v].p, p.slot, p.mass() * bMass);
                        } else {
                            for (size_t k = v; k < j && !over && !stop; ++k)
                                emit(p, *r[k].p, p.slot, p.mass() * r[k].p->mass());
                        }
                        aMass += p.mass();
                    } else {
                        auto p = *r[j++].p;
                        if (scalarB) {
                            while (j < r.size() && r[j].join == key && r[j].slot == p.slot)
                                p.set(p.mass() + r[j++].p->mass());
                        }
                        if (scalarA) {
                            if (aMass)
                                emit(*l[u].p, p, p.slot, p.mass() * aMass);
                        } else {
                            for (size_t k = u; k < i && !over && !stop; ++k)
                                emit(*l[k].p, p, p.slot, p.mass() * l[k].p->mass());
                        }
                        bMass += p.mass();
                    }
                }
            }
        }
        if (!over && c.mask && (common & ~c.mask))
            compact(c);
        c.measure(team);
        return !over && !stop;
    }

    // Finish (A[x] * B[x,y] * C[y]) without expanding every update to
    // A into an intermediate relation. Partition x, privately maintain
    // sum_x A[x]*B[x,y], and replay the C stream in each partition.
    bool chain(const Factor &left, const Factor &edges, const Factor &right, std::vector<Wide> &answer) const {
        const uint x = std::countr_zero(left.mask), y = std::countr_zero(right.mask);
        const auto &xs = plan.columns[tree.nodes[x].column], &ys = plan.columns[tree.nodes[y].column];
        const uint xi = axis(edges.mask, left.mask);
        const Project project(edges.mask, right.mask);
        struct Hash {
            size_t operator()(const Key &k) const { return hash(k[0] + hash(k[1] + hash(k[2] + hash(k[3])))); }
        };
        const bool multi = !std::has_single_bit(right.mask);
        std::unordered_map<Key, uint, Hash> ids;
        if (multi)
            for (const auto &p : right.parts())
                for (const auto &e : p)
                    ids.emplace(e.key, ids.size());
        auto dstId = [&](const Key &k) {
            if (!multi)
                return ys.id[k[0]];
            const auto it = std::as_const(ids).find(k);
            return it == ids.end() ? UINT32_MAX : it->second;
        };
        const size_t ny = multi ? ids.size() : ys.vertices.size();
        size_t lanes = std::min(team, (size_t(1) << 30) / ((n + 2 * ny) * sizeof(Wide)));
        if (!lanes || !xs.id || !ys.id)
            return false;
        using Lane = std::vector<const Pulse *>;
        std::vector<Lane> updates(lanes), links(lanes);
        Lane shared;
        for (const auto &p : left.parts())
            for (const auto &e : p)
                updates[xs.id[e.key[0]] % lanes].push_back(&e);
        for (const auto &p : edges.parts())
            for (const auto &e : p)
                links[xs.id[e.key[xi]] % lanes].push_back(&e);
        for (const auto &p : right.parts())
            for (const auto &e : p)
                shared.push_back(&e);
        auto bySlot = [](const Pulse *a, const Pulse *b) { return a->slot < b->slot; };
        std::sort(shared.begin(), shared.end(), bySlot);
        std::vector<std::vector<Wide>> sums(lanes);
#pragma omp parallel for num_threads(team) schedule(dynamic, 1)
        for (size_t k = 0; k < lanes; ++k) {
            auto &a = updates[k], &b = links[k];
            std::sort(a.begin(), a.end(), bySlot);
            std::sort(b.begin(), b.end(), bySlot);
            struct Arc {
                uint to, next;
                Wide w;
            };
            std::vector<Arc> arcs;
            arcs.reserve(b.size());
            const size_t nx = xs.vertices.size() / lanes + 1;
            std::vector<uint> head(nx, UINT32_MAX);
            std::vector<Wide> l(nx), m(ny), r(ny);
            auto &out = sums[k];
            out.resize(n + 1);
            size_t i = 0, j = 0, h = 0;
            while (!stop && (i < a.size() || j < b.size() || h < shared.size())) {
                const uint u = i < a.size() ? a[i]->slot : UINT32_MAX;
                const uint v = j < b.size() ? b[j]->slot : UINT32_MAX;
                const uint w = h < shared.size() ? shared[h]->slot : UINT32_MAX;
                if (u <= v && u <= w) {
                    const Pulse &p = *a[i++];
                    uint src = xs.id[p.key[0]] / lanes;
                    l[src] += p.mass();
                    for (uint at = head[src]; at != UINT32_MAX; at = arcs[at].next) {
                        auto [dst, next, weight] = arcs[at];
                        Wide d = p.mass() * weight;
                        m[dst] += d;
                        out[u] += d * r[dst];
                    }
                } else if (v <= w) {
                    const Pulse &p = *b[j++];
                    uint src = xs.id[p.key[xi]] / lanes, dst = dstId(project(p.key));
                    if (dst == UINT32_MAX)
                        continue;
                    arcs.push_back({dst, head[src], p.mass()});
                    head[src] = arcs.size() - 1;
                    Wide d = p.mass() * l[src];
                    m[dst] += d;
                    out[v] += d * r[dst];
                } else {
                    const Pulse &p = *shared[h++];
                    uint dst = dstId(p.key);
                    r[dst] += p.mass();
                    out[w] += p.mass() * m[dst];
                }
            }
        }
        if (stop)
            return false;
#pragma omp parallel for num_threads(team) schedule(static)
        for (size_t j = 0; j < n; ++j) {
            Wide s = 0;
            for (auto &part : sums)
                s += part[j + 1];
            answer[j] += s * tree.sign;
        }
        return true;
    }

    // Joint sketch for a multi-column separator.
    double joint(const Factor &a, const Factor &b, uint same) const {
        auto make = [&](const Factor &f) {
            Project project(f.mask, same);
            Factor::Sketch counts{};
#pragma omp parallel num_threads(team)
            {
                Factor::Sketch local{};
#pragma omp for schedule(dynamic, 1)
                for (size_t i = 0; i < f.parts().size(); ++i)
                    for (const auto &p : f.parts()[i]) {
                        Key k = project(p.key);
                        uint h = hash(hash(k[0]) ^ hash(k[1] + 1531) ^ hash(k[2] + 8719) ^ hash(k[3] + 58001));
                        local[h % Factor::width] += (h >> 31) ? 1 : -1;
                    }
#pragma omp critical(estimate_factors)
                for (size_t j = 0; j < Factor::width; ++j)
                    counts[j] += local[j];
            }
            return counts;
        };
        auto x = make(a), y = make(b);
        double sum = 0;
        for (size_t j = 0; j < Factor::width; ++j)
            sum += double(x[j]) * y[j];
        return sum;
    }
    bool compute(std::vector<Wide> &answer) const {
        std::vector<Factor> factors;
        std::array<double, limit> domains{};
        size_t seeds = 0;
        for (uint i = 0; i < tree.size; ++i)
            domains[i] = plan.columns[tree.nodes[i].column].vertices.size();
        for (uint a = 0; a < tree.size; ++a) {
            for (uint bits = tree.adjacent[a] & ~((2u << a) - 1); bits; bits &= bits - 1) {
                uint b = std::countr_zero(bits);
                uint mask = (std::popcount(tree.adjacent[a]) > 1 ? 1u << a : 0) |
                            (std::popcount(tree.adjacent[b]) > 1 ? 1u << b : 0);
                auto &f = factors.emplace_back(mask);
                if (!seed(f, a, b))
                    return false;
                if (!f.size)
                    return true;
                seeds += f.size;
                if (seeds > maxRows)
                    return false;
            }
        }
        // Eliminate all variables that have no incident edge outside
        // the chosen pair. The remaining boundary must fit in Key.
        while (factors.size() > 1) {
            if (factors.size() == 3) {
                for (uint j = 0; j < 3; ++j) {
                    uint l = (j + 1) % 3, r = (j + 2) % 3;
                    uint a = factors[l].mask, b = factors[r].mask;
                    if (!std::has_single_bit(a) || !b || (a & b) || factors[j].mask != (a | b)) {
                        if (!std::has_single_bit(b) || !a || (a & b) || factors[j].mask != (a | b))
                            continue;
                        std::swap(a, b);
                        std::swap(l, r);
                    }
                    if (std::has_single_bit(b) && domains[std::countr_zero(a)] < domains[std::countr_zero(b)])
                        std::swap(l, r);
                    return chain(factors[l], factors[j], factors[r], answer);
                }
            }
            double best = 1e100;
            size_t l = 0, r = 0;
            uint keep = 0;
            size_t live = 0;
            for (const auto &f : factors)
                live += f.size;
            if (live > maxRows)
                return false;
            for (size_t i = 0; i < factors.size(); ++i)
                for (size_t j = i + 1; j < factors.size(); ++j) {
                    auto &a = factors[i], &b = factors[j];
                    uint same = a.mask & b.mask;
                    if (!same)
                        continue;
                    uint other = 0;
                    for (size_t h = 0; h < factors.size(); ++h)
                        if (h != i && h != j)
                            other |= factors[h].mask;
                    uint mask = (a.mask | b.mask) & other;
                    if (std::popcount(mask) > 4)
                        continue;
                    double keys = 1;
                    for (uint m = same; m; m &= m - 1)
                        keys *= domains[std::countr_zero(m)];
                    double width = double(a.size) * b.size / std::min<double>(keys, std::max(a.size, b.size));
                    if (std::has_single_bit(same))
                        width = std::max(width * .25, a.estimate(same, b));
                    else if ((a.mask | b.mask) & ~same & mask)
                        width = std::max(width * .25, joint(a, b, same));
                    double cost = (width + (a.size + b.size) * 0.15) * (1 + 0.35 * std::popcount(mask));
                    if (cost < best) {
                        best = cost;
                        l = i;
                        r = j;
                        keep = mask;
                    }
                }
            if (l == r)
                return false;
            auto &a = factors[l], &b = factors[r];
            Factor out(keep);
            bool ok = product(a, b, out, factors);
            if (!ok)
                return false;
            if (!out.size)
                return true;
            a = std::move(out);
            factors.erase(factors.begin() + r);
        }
        if (factors.empty() || factors[0].mask)
            return false;
        for (const auto &p : factors[0].parts())
            for (const auto &v : p)
                if (v.slot)
                    answer[v.slot - 1] += tree.sign * v.mass();
        return true;
    }
};

bool streaming = false;
bool prepareMessages(const Rows &input, const Delta &delta, size_t n, size_t threads) {
    const View rows(input, nullptr);
    const auto &types = *rows.runs;
    if (!threads || !n || n > (1u << 22) || rows.vertices > (1u << 23) || std::popcount(types.all) > int(limit))
        return false;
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
    std::erase_if(terms, [](auto &t) { return !t.sign; });
    // Start the largest joins first. Different equality partitions have
    // no shared mutable state, even when their input rows coincide.
    auto edges = [](const Tree &tree) {
        uint count = 0;
        for (uint i = 0; i < tree.size; ++i)
            count += std::popcount(tree.adjacent[i]);
        return count;
    };
    std::stable_sort(terms.begin(), terms.end(), [&](auto &a, auto &b) { return edges(a) > edges(b); });
    workers = threads;
    // Keep at least eight workers per large join and bound replication
    // of the per-group input cache when the team spans sockets.
    partitions = std::max<size_t>(1, std::min({terms.size(), size_t(4), threads / 8}));
    streaming = true;
    return true;
}

template <class Done>
bool runMessages(const Rows &input, const Delta &delta, size_t n, size_t cap, std::atomic_bool &stop, Wide *counts,
                 std::vector<size_t> &jobs, Done done) const {
    // Spread independent contractions over groups of cores. Keep
    // the short-lived hash partitions inside each group's place list.
    const size_t groups = partitions;
    const size_t team = workers / groups;
    std::vector<std::vector<Wide>> result(groups);
    std::atomic_bool rejected{false};
    View rows(input, nullptr);
    int levels = omp_get_max_active_levels();
    if (groups > 1)
        omp_set_max_active_levels(std::max(levels, 2));
#pragma omp parallel if (groups > 1) num_threads(groups) proc_bind(spread)
    {
        Messages::Cache cache;
        auto &answer = result[omp_get_thread_num()];
        answer.resize(n);
#pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < terms.size(); ++i) {
            if (stop || rejected)
                continue;
            Messages messages{cache, *this, rows, delta, terms[i], n, team, stop};
            if (!messages.compute(answer))
                rejected = true;
        }
    }
    if (groups > 1)
        omp_set_max_active_levels(levels);
    if (stop || rejected)
        return false;
#pragma omp parallel num_threads(workers)
    {
        size_t length = 0;
#pragma omp for schedule(static) nowait
        for (size_t k = 0; k < n; ++k) {
            Wide sum = 0;
            for (const auto &part : result)
                if (!part.empty())
                    sum += part[k];
            counts[k] = cap == SIZE_MAX ? sum : std::min<Wide>(sum, cap);
            ++length;
        }
        jobs[omp_get_thread_num()] = length;
        done(omp_get_thread_num());
    }
    return true;
}
