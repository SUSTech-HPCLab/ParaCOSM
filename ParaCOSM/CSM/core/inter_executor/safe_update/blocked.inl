// Included in Quotient. Collapse immutable parts meeting the changing
// query at a single vertex. Do this *after* equality inversion, so that
// a coincidence spanning the boundary is still counted exactly once.
struct Eliminate {
    Quotient &plan;
    const View &rows;
    Tree &tree;
    size_t budget;
    size_t lowWater;
    uint moving;
    uint adjacent[limit]{};
    // A pivot on a triangle can be left as a lazy intersection on the
    // chord. Its input factors remain charged and are never overwritten.
    uint deferred[limit][limit]{};
    uint pending = 0;
    size_t pairs = 0, tiles = 0, reduced = 0;
    // Optional fill edges are weighted sparse matrices. Native typed
    // rows remain in the graph and have implicit weight one.
    struct SparseRows {
        std::vector<size_t> offsets, used;
        std::unique_ptr<Arc[]> data;
        std::span<const Arc> operator[](size_t k) const { return {data.get() + offsets[k], used[k]}; }
    };
    struct Matrix {
        SparseRows forward, reverse;
        std::vector<Wide> dense;
        size_t charge;
    };
    std::unique_ptr<Matrix> fill[limit][limit];
    std::vector<Wide> weight[limit];

    const Column &col(uint i) const { return plan.columns[tree.nodes[i].column]; }
    size_t size(uint i) const { return col(i).vertices.size(); }
    bool valid(uint i, uint x) const {
        uint mask = tree.nodes[i].roles;
        return (rows.masks[x] & mask) == mask;
    }
    Wide value(uint i, uint x) const { return weight[i].empty() ? 1 : weight[i][col(i).id[x]]; }
    const Matrix *matrix(uint i, uint j) const { return fill[std::min(i, j)][std::max(i, j)].get(); }
    std::span<const Arc> list(const Matrix &m, uint i, uint j, uint x) const {
        return (i < j ? m.forward : m.reverse)[col(i).id[x]];
    }
    size_t offset(uint i, uint j, size_t x, size_t y) const {
        return i < j ? x * size(j) + y : y * size(i) + x;
    }
    size_t degree(uint i, uint j, uint x) const {
        auto *p = matrix(i, j);
        if (p && !p->dense.empty())
            return size(j);
        return p ? list(*p, i, j, x).size() : rows.neighbors(x, tree.edge(i, j)).size();
    }
    Wide chord(uint i, uint j, uint x, uint y, Wide w) const {
        for (uint m = deferred[i][j]; w && m; m &= m - 1)
            w *= bridge(i, std::countr_zero(m), j, x, y);
        return w;
    }
    template <class Emit> void each(uint i, uint j, uint x, Emit emit) const {
        if (auto *p = matrix(i, j)) {
            if (!p->dense.empty()) {
                const auto id = col(i).id[x];
                for (size_t k = 0; k < size(j); ++k)
                    if (Wide w = p->dense[offset(i, j, id, k)]) {
                        uint y = col(j).vertices[k];
                        emit(y, chord(i, j, x, y, w));
                    }
                return;
            }
            for (auto &v : list(*p, i, j, x))
                emit(v.vertex, chord(i, j, x, v.vertex, v.value));
        } else {
            for (uint y : rows.neighbors(x, tree.edge(i, j)))
                if (valid(j, y))
                    emit(y, chord(i, j, x, y, 1));
        }
    }
    Wide lookup(uint i, uint j, uint x, uint y) const {
        if (auto *p = matrix(i, j)) {
            if (!p->dense.empty())
                return chord(i, j, x, y, p->dense[offset(i, j, col(i).id[x], col(j).id[y])]);
            auto row = list(*p, i, j, x);
            auto it = std::lower_bound(row.begin(), row.end(), Arc{0, y});
            return it != row.end() && it->vertex == y ? chord(i, j, x, y, it->value) : 0;
        }
        auto row = rows.neighbors(x, tree.edge(i, j));
        return chord(i, j, x, y, std::binary_search(row.begin(), row.end(), y));
    }

    // Deleting an articulation reveals immutable components. A vertex
    // incident to a possible insertion can never belong to such a part.
    uint removable() const {
        uint active = moving;
        if (!active)
            return 0;
        const uint all = (1u << tree.size) - 1;
        uint result = 0;
        for (uint i = 0; i < tree.size; ++i) {
            const uint rest = all ^ (1u << i);
            uint seen = active & rest;
            for (uint wave = seen; wave;) {
                uint v = std::countr_zero(wave);
                uint next = tree.adjacent[v] & rest & ~seen;
                seen |= next;
                wave = (wave & (wave - 1)) | next;
            }
            result |= rest ^ seen;
        }
        return result;
    }

    template <class Fn> void blocks(uint i, Fn process) {
        const size_t n = size(i);
        // One writer owns a complete range of boundary vertices.
        // A block never emits triples to the next elimination step.
        const size_t lanes = 2 * omp_get_num_threads();
        const size_t block = std::clamp<size_t>((n + lanes - 1) / lanes, 1, 2048);
        tiles += (n + block - 1) / block;
#pragma omp taskloop shared(process) grainsize(1)
        for (size_t first = 0; first < n; first += block) {
            for (size_t k = first; k < std::min(first + block, n); ++k) {
                uint x = col(i).vertices[k];
                if (valid(i, x))
                    process(k, x);
            }
        }
    }
    bool reserve(size_t bytes) {
        if (bytes > budget)
            return false;
        budget -= bytes;
        lowWater = std::min(lowWater, budget);
        return true;
    }
    Wide bridge(uint a, uint i, uint b, uint x, uint z) const {
        Wide sum = 0;
        if (degree(a, i, x) > degree(b, i, z)) {
            std::swap(a, b);
            std::swap(x, z);
        }
        each(a, i, x, [&](uint y, Wide xy) {
            if (Wide yz = lookup(i, b, y, z))
                sum += xy * value(i, y) * yz;
        });
        return sum;
    }
    bool unary(uint a, uint i, uint j) {
        if (weight[a].empty()) {
            if (!reserve(size(a) * sizeof(Wide)))
                return false;
            weight[a].assign(size(a), 1);
        }
        // A few very high-degree boundary vertices leave most workers
        // idle. Partition the interior column instead and reduce its
        // contributions to the small output vector in block order.
        if (j != limit && size(i) < size(j))
            std::swap(i, j);
        if (size(a) < 128 && size(i) > 8192) {
            const size_t parts = 4 * omp_get_num_threads();
            const size_t bytes = parts * size(a) * sizeof(Wide);
            if (bytes <= budget) {
                reserve(bytes);
                std::vector<Wide> subtotal(parts * size(a));
                tiles += parts;
#pragma omp taskloop grainsize(1) shared(subtotal)
                for (size_t p = 0; p < parts; ++p) {
                    for (size_t k = p * size(i) / parts; k < (p + 1) * size(i) / parts; ++k) {
                        const uint y = col(i).vertices[k];
                        if (!valid(i, y))
                            continue;
                        const Wide f = value(i, y);
                        if (f)
                            each(i, a, y, [&](uint x, Wide xy) {
                                Wide other = j == limit ? 1 : bridge(a, j, i, x, y);
                                subtotal[p * size(a) + col(a).id[x]] += f * xy * other;
                            });
                    }
                }
                for (size_t k = 0; k < size(a); ++k) {
                    Wide sum = 0;
                    for (size_t p = 0; p < parts; ++p)
                        sum += subtotal[p * size(a) + k];
                    weight[a][k] *= sum;
                }
                budget += bytes;
                return true;
            }
        }
        blocks(a, [&](size_t k, uint x) {
            Wide sum = 0;
            each(a, i, x, [&](uint y, Wide xy) {
                Wide f = xy * value(i, y);
                if (!f)
                    return;
                if (j == limit) {
                    sum += f;
                    return;
                }
                // Contract a closed triangle directly to its marginal.
                // Iterate the shorter of the two remaining rows.
                sum += f * bridge(a, j, i, x, y);
            });
            weight[a][k] *= sum;
        });
        return true;
    }
    // Build the two orientations independently. Prefix sums allocate
    // disjoint output ranges without a serial, random-write transpose.
    // Each direction is bounded by the same sum of degree products.
    void sparseRows(SparseRows &out, uint a, uint i, uint b) {
        out.offsets.resize(size(a) + 1);
        out.used.resize(size(a));
        blocks(a, [&](size_t k, uint x) {
            size_t n = 0;
            each(a, i, x, [&](uint y, Wide) { n += degree(i, b, y); });
            out.offsets[k + 1] = n;
        });
        std::partial_sum(out.offsets.begin(), out.offsets.end(), out.offsets.begin());
        out.data.reset(new Arc[out.offsets.back()]);
        blocks(a, [&](size_t k, uint x) {
            Arc *dst = out.data.get() + out.offsets[k];
            size_t n = 0;
            each(a, i, x, [&](uint y, Wide xy) {
                Wide f = xy * value(i, y);
                if (f)
                    each(i, b, y, [&](uint z, Wide yz) { dst[n++] = {f * yz, z}; });
            });
            std::sort(dst, dst + n);
            size_t kept = 0;
            for (size_t j = 0; j < n; ++j) {
                if (kept && dst[kept - 1].vertex == dst[j].vertex)
                    dst[kept - 1].value += dst[j].value;
                else
                    dst[kept++] = dst[j];
            }
            out.used[k] = kept;
        });
    }
    bool binary(uint a, uint i, uint b, size_t bytes) {
        if (!reserve(bytes))
            return false;
        auto result = std::make_unique<Matrix>();
        result->charge = bytes;
        if (bytes == size(a) * size(b) * sizeof(Wide)) {
            // Use a rectangular table for a small opposite domain.
            // Scatter via the larger side to avoid one serial hub.
            result->dense.resize(size(a) * size(b));
            if (size(a) < size(b))
                std::swap(a, b);
            blocks(a, [&](size_t k, uint x) {
                each(a, i, x, [&](uint y, Wide xy) {
                    Wide f = xy * value(i, y);
                    if (f)
                        each(i, b, y, [&](uint z, Wide yz) {
                            result->dense[offset(a, b, k, col(b).id[z])] += f * yz;
                        });
                });
            });
            pairs += result->dense.size();
        } else {
            if (a > b)
                std::swap(a, b);
            sparseRows(result->forward, a, i, b);
            sparseRows(result->reverse, b, i, a);
            auto &counts = result->forward.used;
            pairs += std::accumulate(counts.begin(), counts.end(), size_t{0});
        }
        if (a > b)
            std::swap(a, b);
        fill[a][b] = std::move(result);
        adjacent[a] |= 1u << b;
        adjacent[b] |= 1u << a;
        return true;
    }
    void remove(uint i, bool retain = false) {
        for (uint m = adjacent[i]; m; m &= m - 1) {
            uint a = std::countr_zero(m);
            adjacent[a] &= ~(1u << i);
            auto &p = fill[std::min(a, i)][std::max(a, i)];
            if (!retain && p) {
                budget += p->charge;
                p.reset();
            }
        }
        if (!retain) {
            budget += weight[i].size() * sizeof(Wide);
            std::vector<Wide>().swap(weight[i]);
        }
        adjacent[i] = 0;
        pending &= ~(1u << i);
        ++reduced;
    }
#include "block_cycle.inl"

    struct Step {
        uint a, i, b;
        bool pair;
        size_t bytes, score = SIZE_MAX;
    };
    size_t paths(uint i, uint a, uint b) const {
        size_t visits = 0;
        for (uint x : col(i).vertices) {
            if (valid(i, x))
                visits += degree(i, a, x) * degree(i, b, x);
            if (visits > (1u << 27))
                break;
        }
        return visits;
    }
    // A static triangle between two changing regions is a weighted
    // edge, not a unary marginal. Store just the orientation used by
    // postorder propagation. A residual cycle needs a different kernel.
    bool attach(Tree &out, uint x, uint y, uint a, uint b) {
        if (out.nodes[x].parent != y) {
            std::swap(x, y);
            std::swap(a, b);
        }
        if (out.nodes[x].parent != y || out.folded || matrix(a, b))
            return false;
        // Meet the changing cycle and the other arm at the bridge.
        // Repeated arrivals then update one subtotal instead of probing
        // every matching cycle pair for every path to this vertex.
        if (!retained && out.core && !out.lifted() && !out.open && out.nodes[x].children &&
            (out.path[0] == y || out.path[1] == y) && plan.reroot(*rows.runs, out, x)) {
            std::swap(x, y);
            std::swap(a, b);
        }
        size_t edges = 0;
        for (uint v : col(a).vertices)
            if (valid(a, v))
                edges += degree(a, b, v);
        const size_t bytes = size(a) * sizeof(std::vector<Arc>) + edges * sizeof(Arc);
        if (!reserve(bytes))
            return false;
        auto bridge = std::make_shared<Bridge>(size(a));
        blocks(a, [&](size_t k, uint v) {
            auto &row = (*bridge)[k];
            row.reserve(degree(a, b, v));
            each(a, b, v, [&](uint z, Wide w) {
                if (w)
                    row.push_back({w, z});
            });
        });
        out.nodes[x].bridge = std::move(bridge);
        retained += bytes;
        return true;
    }
    // Contract only onto a bridge. If a third path also connects
    // the endpoints the original cyclic kernel must see that pivot.
    bool alternate(uint a, uint b, uint skip) const {
        uint seen = (1u << a) | (1u << skip);
        uint wave = adjacent[a] & ~(seen | (1u << b));
        while (wave) {
            uint i = std::countr_zero(wave);
            seen |= 1u << i;
            if (adjacent[i] & (1u << b))
                return true;
            wave = (wave & (wave - 1)) | (adjacent[i] & ~seen);
        }
        return false;
    }
    size_t retained = 0;
    // A single attachment that is incident to updates will survive
    // contraction. Its marginal is determined by the exact partition
    // inside the cut and by the roles at this boundary alone.
    std::vector<uint> signature() const {
        const uint inside = removable();
        uint outside = 0;
        for (uint m = inside; m; m &= m - 1)
            outside |= tree.adjacent[std::countr_zero(m)];
        outside &= ~inside;
        if (!std::has_single_bit(outside) || !(moving & outside))
            return {};
        std::vector<uint> key{tree.nodes[std::countr_zero(outside)].roles};
        for (uint m = inside; m; m &= m - 1)
            key.push_back(tree.nodes[std::countr_zero(m)].roles);
        return key;
    }
    bool run(const Node *cached = nullptr) {
        pending = removable();
        uint keep = ((1u << tree.size) - 1) ^ pending;
        for (uint i = 0; i < tree.size; ++i)
            adjacent[i] = tree.adjacent[i];
        if (cached) {
            if (!cached->factor)
                return false;
            for (auto &edges : adjacent)
                edges &= keep;
            pending = 0;
        }
        while (pending) {
            Step best{};
            for (uint m = pending; m; m &= m - 1) {
                uint i = std::countr_zero(m);
                uint n = adjacent[i];
                if (std::popcount(n) != 1)
                    continue;
                uint a = std::countr_zero(n);
                if (size(a) < best.score)
                    best = {a, i, limit, false, 0, size(a)};
            }
            if (best.score == SIZE_MAX && contractLoop())
                continue;
            // Re-evaluate after each contraction. Width two with a
            // triangle closure may need no intermediate matrix at all.
            if (best.score == SIZE_MAX) {
                for (uint m = pending; m; m &= m - 1) {
                    uint i = std::countr_zero(m);
                    uint n = adjacent[i];
                    if (std::popcount(n) != 2)
                        continue;
                    uint a = std::countr_zero(n), b = std::countr_zero(n & (n - 1));
                    if ((n & pending) && (adjacent[a] & (1u << b))) {
                        if ((pending & (1u << a)) && std::popcount(adjacent[a]) == 2)
                            std::swap(a, b);
                        if ((pending & (1u << b)) && std::popcount(adjacent[b]) == 2) {
                            size_t visits = paths(i, a, b);
                            if (visits < best.score)
                                best = {a, i, b, false, 0, visits};
                            continue;
                        }
                    }
                    if (adjacent[a] & (1u << b)) {
                        // Score the work of testing the chord instead of
                        // the much larger unconstrained two-hop join.
                        if (best.score > 1)
                            best = {a, i, b, true, 0, 1};
                        continue;
                    }
                    size_t visits = paths(i, a, b);
                    if (visits > (1u << 27))
                        continue;
                    size_t bytes = (size(a) + size(b) + 1) * 2 * sizeof(size_t) + visits * 2 * sizeof(Arc);
                    bytes = std::min(bytes, size(a) * size(b) * sizeof(Wide));
                    size_t score = visits + bytes / sizeof(Wide);
                    if (bytes <= budget && score < best.score)
                        best = {a, i, b, true, bytes, score};
                }
            }
            if (best.score == SIZE_MAX)
                return false;
            const auto [a, i, b, pair, bytes, score] = best;
            if (pair && !bytes) {
                deferred[a][b] |= 1u << i;
                deferred[b][a] |= 1u << i;
                remove(i, true);
                continue;
            }
            if (pair) {
                if (!binary(a, i, b, bytes))
                    return false;
            } else {
                if (!unary(a, i, b))
                    return false;
                if (b != limit)
                    remove(b);
            }
            remove(i);
        }
        for (uint m = keep & ~moving; m; m &= m - 1) {
            const uint i = std::countr_zero(m);
            if (std::popcount(adjacent[i]) != 2)
                continue;
            uint a = std::countr_zero(adjacent[i]);
            uint b = std::countr_zero(adjacent[i] & (adjacent[i] - 1));
            if (!(adjacent[a] & (1u << b)) || alternate(a, b, i) ||
                (rows.runs->changing & (1u << tree.edge(a, b))))
                continue;
            deferred[a][b] |= 1u << i;
            deferred[b][a] |= 1u << i;
            remove(i, true);
            keep &= ~(1u << i);
        }
        uint mapped[limit]{};
        Tree next;
        next.sign = tree.sign;
        for (uint m = keep; m; m &= m - 1) {
            uint i = std::countr_zero(m);
            mapped[i] = next.size;
            auto &node = next.nodes[next.size++];
            node.roles = tree.nodes[i].roles;
            if (cached && cached->roles == node.roles)
                node.factor = cached->factor;
            if (!weight[i].empty())
                node.factor = std::make_shared<std::vector<Wide>>(std::move(weight[i]));
        }
        Tree out;
        if (!plan.orient(*rows.runs, std::move(next), &out) || !out.size)
            return false;
        for (uint m = keep; m; m &= m - 1) {
            const uint i = std::countr_zero(m);
            for (uint a = adjacent[i] & ((1u << i) - 1); a; a &= a - 1) {
                uint j = std::countr_zero(a);
                if (deferred[i][j] && !attach(out, mapped[i], mapped[j], i, j))
                    return false;
            }
        }
        tree = std::move(out);
        return true;
    }
};
