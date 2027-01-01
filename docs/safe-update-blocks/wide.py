"""Static sparse joins for cores with a three-vertex cover.

Each interior is summed using a sort and segmented reduction. Intersect
the resulting coordinate tables on the cover and check all direct edges.
This works on the two endpoint graphs without any replay machinery.
"""
from itertools import combinations
from math import prod

import numpy as np
from scipy.sparse import csr_matrix
from static import MAX, multiply


def cover(core, weights):
    candidates = []
    for axes in combinations(core, 3):
        rest = [i for i in core if i not in axes]
        if (rest and all(set(core[i]) <= set(axes) for i in rest)
                and any(len(core[i]) == 3 for i in rest)):
            candidates.append(axes)
    if not candidates:
        return None
    counts = {i: int(np.count_nonzero(w)) for i, w in weights.items()}
    return min(candidates, key=lambda axes: prod(counts[i] for i in axes))


def encode(sizes, cols):
    assert prod(sizes) <= MAX
    code = np.zeros(len(cols[0]), dtype=np.uint64)
    for n, col in zip(sizes, cols):
        code *= n
        code += col.astype(np.uint64)
    return code


def reduce_star(i, nbrs, core, edges, weights, ids, sizes):
    sources = np.flatnonzero(weights[i])
    local = np.full(len(weights[i]), -1, dtype=np.int32)
    local[sources] = np.arange(len(sources))
    cols, degrees = [], []
    for j in nbrs:
        u, v, _ = edges[core[i][j]]
        x, y = local[u], ids[j][v]
        ok = (x >= 0) & (y >= 0)
        m = csr_matrix((np.ones(ok.sum(), np.uint8), (x[ok], y[ok])),
                       shape=(len(sources), sizes[j]))
        cols.append(m)
        degrees.append(np.diff(m.indptr).astype(np.int64))
    width = np.prod(degrees, axis=0)
    nnz = int(width.sum())
    if not nnz:
        return None
    if nnz > 24000000:
        raise MemoryError(f"star {i} toward {nbrs} needs {nnz} coordinates from {core}")
    rows = np.repeat(np.arange(len(sources)), width)
    ix = np.arange(nnz) - (width.cumsum() - width)[rows]
    targets = []
    for m, d in zip(cols, degrees):
        targets.append(m.indices[m.indptr[rows] + ix % d[rows]])
        ix //= d[rows]
    keys = encode([sizes[j] for j in nbrs], targets)
    order = np.argsort(keys)
    keys = keys[order]
    starts = np.r_[0, np.flatnonzero(keys[1:] != keys[:-1]) + 1]
    values = weights[i][sources[rows[order]]]
    if int(values.max()) * nnz > MAX:
        values = values.astype(object)
    return keys[starts], np.add.reduceat(values, starts)


def count(axes, core, weights, edges):
    if any(not w.any() for w in weights.values()):
        return 0
    ids, sizes, factors = {}, {}, {}
    for i in axes:
        nz = np.flatnonzero(weights[i])
        sizes[i] = len(nz)
        factors[i] = weights[i][nz]
        ids[i] = np.full(len(weights[i]), -1, dtype=np.int32)
        ids[i][nz] = np.arange(len(nz))
    keys = values = None
    for i in sorted(set(core)-set(axes), key=lambda i: (-len(core[i]), i)):
        nbrs = [j for j in axes if j in core[i]]
        table = reduce_star(i, nbrs, core, edges, weights, ids, sizes)
        if table is None:
            return 0
        other, marginal = table
        if keys is None:
            assert len(nbrs) == len(axes)
            keys, values = table
            coords = {}
            left = keys.copy()
            for j in reversed(axes):
                coords[j] = (left % sizes[j]).astype(np.int32)
                left //= sizes[j]
        else:
            probe = encode([sizes[j] for j in nbrs], [coords[j] for j in nbrs])
            idx = np.searchsorted(other, probe).clip(max=len(other)-1)
            values = multiply(values, np.where(other[idx] == probe, marginal[idx], 0))
    for a, b in combinations(axes, 2):
        if b in core[a]:
            u, v, _ = edges[core[a][b]]
            x, y = ids[a][u], ids[b][v]
            ok = (x >= 0) & (y >= 0)
            allowed = encode([sizes[a], sizes[b]], [x[ok], y[ok]])
            requested = encode([sizes[a], sizes[b]], [coords[a], coords[b]])
            values[~np.isin(requested, allowed, kind="sort")] = 0
    for j in axes:
        values = multiply(values, factors[j][coords[j]])
    return sum(map(int, values))


def pendant(core, weights, edges):
    """Evaluate a pendant triangle before choosing a residual cover."""
    for a, nbrs in core.items():
        if len(nbrs) < 4:
            continue
        for b, c in combinations(nbrs, 2):
            if set(core[b]) != {a, c} or set(core[c]) != {a, b}:
                continue
            if np.count_nonzero(weights[c]) < np.count_nonzero(weights[b]):
                b, c = c, b
            n = len(weights[a])
            axis = np.arange(n, dtype=np.int32)
            table = reduce_star(c, [a, b], core, edges, weights, {a: axis, b: axis}, {a: n, b: n})
            if table is None:
                return {}, {}
            keys, vals = table
            x, y, _ = edges[core[a][b]]
            probe = encode([n, n], [x, y])
            idx = np.searchsorted(keys, probe).clip(max=len(keys)-1)
            ok = keys[idx] == probe
            if not ok.any():
                return {}, {}
            vals = multiply(vals[idx[ok]], weights[b][y[ok]])
            if int(vals.max()) * len(vals) > MAX:
                vals = vals.astype(object)
            summed = np.zeros(n, dtype=vals.dtype)
            np.add.at(summed, x[ok], vals)
            reduced = {i: {j: t for j, t in links.items() if j not in (b, c)}
                       for i, links in core.items() if i not in (b, c)}
            w = {i: weights[i] for i in reduced}
            w[a] = multiply(w[a], summed)
            return reduced, w
    return None
