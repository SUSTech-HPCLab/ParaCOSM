// Included inside Quotient. On grouped rows without edge labels, an
// unordered pair of vertex labels identifies an edge class. Role masks
// enforce endpoint labels even for equalities. Keep the original delta
// and writer completely unchanged.
// Identifying two equally labelled roles at distance >= 5 in
// a tree produces a simple cycle that cannot be represented as
// parallel two-hop paths. Reject before allocating candidate columns.
static bool projectable(const Graph &q) {
    for (uint i = 0; i < q.NumVertices(); ++i) {
        uint distant = 0;
        for (uint j = i + 1; j < q.NumVertices(); ++j)
            if (q.GetVertexLabel(i) == q.GetVertexLabel(j))
                distant |= 1u << j;
        uint seen = 1u << i, level = seen;
        for (unsigned depth = 0; distant && depth < 4; ++depth) {
            uint next = 0;
            for (uint m = level; m; m &= m - 1)
                for (uint j : q.GetNeighbors(std::countr_zero(m)))
                    next |= 1u << j;
            level = next & ~seen;
            seen |= level;
            distant &= ~seen;
        }
        if (distant)
            return false;
    }
    return true;
}

struct LabelPairs {
    EdgeRuns types;
    uint8_t pair[16][16]{}, dest[16][17]{};
    std::unique_ptr<uint[]> masks;

    LabelPairs(const Rows &rows, const Graph &q, const uint *support, size_t threads)
        : types(rows.data, q, false), masks(new uint[rows.vertices]) {
        uint compatible[16]{};
        for (uint i = 0; i < q.NumVertices(); ++i) {
            uint x = q.GetVertexLabel(i);
            compatible[x] |= 1u << i;
            types.all |= 1u << i;
            if (q.GetDegree(i) > 1)
                types.internal |= 1u << i;
            for (uint j : q.GetNeighbors(i)) {
                uint y = q.GetVertexLabel(j);
                if (!pair[x][y]) {
                    uint c = ++types.maxWidth;
                    pair[x][y] = pair[y][x] = c;
                    dest[x][c] = y + 1;
                    dest[y][c] = x + 1;
                    types.changing |= 1u << c;
                }
                types.roles[i].adjacent |= 1u << j;
                types.roles[i].slot[j] = pair[x][y];
            }
        }
        for (uint i = 0; i < q.NumVertices(); ++i)
            types.conflict[i] = compatible[q.GetVertexLabel(i)];
#pragma omp parallel for num_threads(threads) schedule(static)
        for (uint v = 0; v < rows.vertices; ++v)
            masks[v] = compatible[rows.labels[v]] & (support ? support[v] : ~0u);
    }
};
std::unique_ptr<LabelPairs> projection;

// The same parent -> child label run serves the immutable forest,
// candidate widths and snapshot restore. The reverse direction uses
// the other run. A typed input already has symmetric slot numbers.
struct View {
    const Rows &input;
    const LabelPairs *pairs;
    const EdgeRuns *runs;
    const uint *masks;
    const size_t vertices;
    View(const Rows &base, const LabelPairs *projected = nullptr)
        : input(base), pairs(projected), runs(pairs ? &pairs->types : base.runs),
          masks(pairs ? pairs->masks.get() : base.masks.get()), vertices(base.vertices) {}

    uint slot(uint x, uint y, uint edge) const {
        return pairs ? pairs->pair[input.labels[x]][input.labels[y]] : runs->code(0, 0, edge);
    }
    std::span<const uint> neighbors(uint v, uint code) const {
        if (!pairs)
            return input.neighbors(v, code);
        uint label = pairs->dest[input.labels[v]][code];
        return label ? input.neighbors(v, label - 1) : std::span<const uint>{};
    }
};
