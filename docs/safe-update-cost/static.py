"""Independent static LS check. Eliminate leaves of homomorphism joins on
the two endpoint graphs and enforce inequality by partition inversion.
There is no executor code or per-update replay in this calculation.
"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import prod
from pathlib import Path
import numpy as np

from analyze import catalog, key, read, write
from exact import graph, query

MAX = (1 << 64) - 1


def domains(n, edges, q):
    allowed = {}
    for a, adj in q.items():
        allowed[a] = np.ones(n, bool)
        for t, degree in Counter(adj.values()).items():
            allowed[a] &= np.bincount(edges[t][0], minlength=n) >= degree
    for _ in range(2):
        prev = allowed
        allowed = {}
        for a, adj in q.items():
            keep = prev[a].copy()
            for b, t in adj.items():
                u, v = edges[t]
                seen = np.zeros(n, bool)
                seen[u[prev[b][v]]] = True
                keep &= seen
            allowed[a] = keep
    return allowed


def terms(q, free, allowed, with_core=False):
    # Build blocks in decreasing graph degree order. Identifying two
    # roles adds one equality and multiplies the coefficient by -|block|.
    conflict = {a: {b for b in free if a != b and b not in q[a] and
                    (allowed[a] & allowed[b]).any()} for a in free}

    def recurse(todo, blocks, coeff):
        if todo:
            x, *rest = todo
            yield from recurse(rest, blocks + [(x,)], coeff)
            for i, b in enumerate(blocks):
                if all(v in conflict[x] for v in b):
                    yield from recurse(rest, blocks[:i] + [b + (x,)] + blocks[i + 1:], -coeff * len(b))
            return
        index = {x: b for b in blocks for x in b}
        adjacency = {b: {} for b in blocks}
        for a in free:
            for v, t in q[a].items():
                if v in free:
                    source, target = index[a], index[v]
                    if adjacency[source].setdefault(target, t) != t:
                        return
        steps = []
        while adjacency:
            leaf = min(adjacency, key=lambda b: len(adjacency[b]))
            nbrs = adjacency.pop(leaf)
            if not nbrs:
                steps.append((leaf, None, None))
            elif len(nbrs) == 1:
                parent, t = next(iter(nbrs.items()))
                del adjacency[parent][leaf]
                steps.append((leaf, parent, t))
            else:
                if not with_core:
                    raise ValueError("cyclic term")
                adjacency[leaf] = nbrs
                break
        yield (coeff, steps, adjacency) if with_core else (coeff, steps)

    yield from recurse(sorted(free, key=lambda x: -len(q[x])), [], 1)


def multiply(a, b):
    if a.dtype != object and b.dtype != object and int(a.max()) * int(b.max()) > MAX:
        a = a.astype(object)
    return a * b


def push(values, edge):
    u, v, fanout = edge
    if values.dtype != object and int(values.max()) * fanout > MAX:
        values = values.astype(object)
    out = np.zeros_like(values)
    np.add.at(out, v, values[u])
    return out


def static_count(q, allowed, edges, core_join=None):
    small = {a: np.flatnonzero(d) for a, d in allowed.items() if d.sum() <= 16}
    if any(not len(d) for d in small.values()):
        return 0
    # With a general residual join we can also eliminate the whole
    # pattern. Keep rare roles free if a binding would be too large,
    # adjacent to another fixed role or sharing its domain with a free role.
    if core_join and (prod(map(len, small.values())) > 64 or len(small) == len(q)
                      or any(set(q[a]) & small.keys() for a in small)
                      or any(allowed[b][d].any() for d in small.values() for b in set(q) - small.keys())):
        small = {}
    free = set(q) - small.keys()
    assert (small or core_join) and free and prod(map(len, small.values())) <= 64
    assert all(not (set(q[a]) & small.keys()) for a in small)
    selected = np.logical_or.reduce([allowed[a] for a in free])
    assert all(not selected[d].any() for d in small.values())
    where = np.full(len(selected), -1, np.int32)
    where[selected] = np.arange(selected.sum())
    candidates = {a: allowed[a][selected] for a in free}
    algebra = list(terms(q, free, allowed, with_core=True))
    compact = {}
    for t in {q[a][b] for a in free for b in q[a] if b in free}:
        x, y = edges[t]
        valid = selected[x] & selected[y]
        u, v = where[x[valid]], where[y[valid]]
        if not len(u):
            return 0
        compact[t] = u, v, int(np.bincount(v).max())
    gates = {}
    for a in small:
        for t in set(q[a].values()):
            x, y = edges[t]
            for v in small[a]:
                ids = where[y[x == v]]
                gates[v, t] = ids[ids >= 0]
            if not any(len(gates[v, t]) for v in small[a]):
                return 0
    total = 0
    for values in product(*small.values()):
        if len(set(values)) < len(values):
            continue
        masks = dict(candidates)
        for a, x in zip(small, values):
            for b, t in q[a].items():
                keep = np.zeros_like(masks[b])
                keep[gates[x, t]] = True
                masks[b] = masks[b] & keep
        if any(not m.any() for m in masks.values()):
            continue
        # Cache a message by the entire labelled expression within this
        # binding. Integer arrays promote to Python integers before overflow.
        cache = {}
        for coeff, steps, core in algebra:
            expr = {b: (b,) for b, _, _ in steps}
            expr.update({b: (b,) for b in core})
            for b, parent, t in steps:
                label = expr[b]
                if (label, t) not in cache:
                    val = np.logical_and.reduce([masks[a] for a in b]).astype(np.uint64)
                    for child in label[1:]:
                        val = multiply(val, cache[child])
                    if parent is None:
                        weight = sum(map(int, val[val != 0]))
                    else:
                        weight = push(val, compact[t])
                    # Include the outgoing edge type or root status.
                    cache[label, t] = weight
                if parent is None:
                    coeff *= cache[label, t]
                    if not coeff:
                        break
                else:
                    expr[parent] += ((label, t),)
            if coeff and core:
                if not core_join:
                    raise ValueError("cyclic term")
                weights = {}
                for b in core:
                    val = np.logical_and.reduce([masks[a] for a in b]).astype(np.uint64)
                    for child in expr[b][1:]:
                        val = multiply(val, cache[child])
                    weights[b] = val
                coeff *= core_join(core, weights, compact)
            total += coeff
    assert total >= 0
    return total


def verify(item):
    k, q, expected = item
    allowed = domains(n, final, q)
    initial = static_count(q, allowed, base)
    ending = static_count(q, allowed, final)
    delta = ending - initial
    assert delta == expected, (k, expected, initial, ending, delta)
    return dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], initial=initial, final=ending, delta=delta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("trials", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    cases = {}
    for r in read(args.trials):
        if r["ds"] != "LS" or r["status"] != "OK" or r["kernel"] not in ("quotient", "separator"):
            continue
        if r["valid"] != "ok" or int(r["at_cap"]):
            continue
        k = key(r)
        cases[k] = (k, query(args.data / catalog[k]["path"]), int(r["pos"]) + (int(r["wraps"]) << 64))
    wanted = {t for _, q, _ in cases.values() for adj in q.values() for t in adj.values()}
    n, base, final = graph(args.data / "exp/LS.bin", wanted)
    # Linux with fork shares the immutable input arrays.
    import multiprocessing
    entries = []
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        for r in pool.map(verify, cases.values()):
            entries.append(r)
            print("PASS", r, flush=True)
            write(args.out, entries)
