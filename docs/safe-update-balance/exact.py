"""Independent static check of large counts on a trusted single-label pack.

For insertion-only simple graphs the delta equals final minus initial
embeddings. Enumerate a small vertex cover and assign remaining roles to
classes of interchangeable vertices by subset DP using Python integers.
No executor code, replay, anchor selection or dynamic intersections.
"""

import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path
import numpy as np
from results import catalog, key, read, write
from static_forest import Unsupported, forest_count


def graph(path, wanted):
    raw = np.memmap(path, mode="r", dtype=np.uint32)
    _, n, m, labels, _, updates = map(int, raw[:6])
    assert labels == 1 and not raw[6 : n + 6].any()
    data = memoryview(raw)
    cursor = 6 + n
    lengths = np.empty(n, dtype=np.int32)
    for v in range(n):
        length = data[cursor]
        lengths[v] = length
        cursor += 3 + 2 * length
    assert cursor + 3 * updates == len(raw) and lengths.sum() == 2 * m
    # The pack stores each row as three header words, ids, then types.
    # Each preceding row adds an extra label array beyond the
    # cumulative neighbour count already covered by arange.
    offsets = np.arange(n, dtype=np.int64) * 3 + (n + 9) + lengths.cumsum() - lengths
    src = np.repeat(np.arange(n, dtype=np.uint32), lengths)
    positions = np.arange(2 * m, dtype=np.int64) + offsets[src]
    dst = raw[positions]
    edge = raw[positions + lengths[src]]
    assert dst.max() < n and edge.max() < raw[4]
    changes = raw[cursor:].reshape(-1, 3)
    base, final = {}, {}
    for t in wanted:
        mask = edge == t
        u, v = src[mask], dst[mask]
        x, y = changes[changes[:, 2] == t, :2].T
        base[t] = u, v
        final[t] = np.concatenate((u, x, y)), np.concatenate((v, y, x))
    return n, base, final


def query(path):
    q = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        tag, *fields = line.split()
        if tag == "v":
            i, label = map(int, fields)
            assert label == 0
            q[i] = {}
        elif tag == "e":
            a, b, t = map(int, fields)
            assert a != b and b not in q[a]
            q[a][b] = q[b][a] = t
    return q


def class_count(signature, weights, width):
    # Each class can supply any subset of the roles in its signature.
    # A subset of size k has (n)_k assignments. If it includes the
    # weighted role, choose it first, then fill k-1 slots from n-1.
    sizes = np.bincount(signature)
    masses = np.bincount(signature, weights=weights) if weights is not None else sizes
    dp = [0] * (1 << width)
    dp[0] = 1
    for m in map(int, np.flatnonzero(sizes)):
        if not m:
            continue
        n, mass = int(sizes[m]), int(masses[m])
        choices = []
        s = m
        while s:
            k = s.bit_count()
            if k <= n:
                choices.append((s, math.perm(n - 1, k - 1) * (mass if s & 1 else n)))
            s = (s - 1) & m
        for used in range(len(dp) - 1, -1, -1):
            if dp[used]:
                for take, count in choices:
                    if not take & used:
                        dp[used | take] += dp[used] * count
    return dp[-1]


def count(n, edges, q):
    domains = {}
    for a, adj in q.items():
        ok = np.ones(n, dtype=bool)
        for t, required in Counter(adj.values()).items():
            ok &= np.bincount(edges[t][0], minlength=n) >= required
        domains[a] = ok
    for _ in range(2):
        previous = domains
        domains = {}
        for a, adj in q.items():
            ok = previous[a].copy()
            for b, t in adj.items():
                x, y = edges[t]
                seen = np.zeros(n, dtype=bool)
                seen[x[previous[b][y]]] = True
                ok &= seen
            if not ok.any():
                return 0
            domains[a] = ok

    cover = {a: np.flatnonzero(d) for a, d in domains.items() if d.sum() <= 64}
    if not cover or math.prod(map(len, cover.values())) > 1024:
        raise Unsupported("large cover")
    rest = sorted(set(q) - cover.keys())
    inside = [(a, b) for a in rest for b in q[a] if b in rest and a < b]
    weighted = None
    if inside:
        if len(inside) > 1:
            return forest_count(edges, q, domains)
        for leaf in inside[0]:
            if len(q[leaf]) == 1 and not any(
                (domains[a] & domains[leaf]).any() for a in q if a != leaf
            ):
                parent, t = next(iter(q[leaf].items()))
                x, y = edges[t]
                weighted = np.bincount(x[domains[leaf][y]], minlength=n)
                # The sum of integer weights in any bucket fits exactly
                # in the binary64 accumulator used by numpy.bincount.
                assert int(weighted.sum()) < 2**53
                rest.remove(leaf)
                rest.remove(parent)
                rest.insert(0, parent)
                break
        else:
            raise Unsupported("leaf collision")
    if not rest or len(rest) > 10:
        raise Unsupported("residual width")
    assert all(b in cover or b not in rest for a in rest for b in q[a])
    viable = np.flatnonzero(np.logical_or.reduce([domains[a] for a in rest]))
    where = np.full(n, -1, dtype=np.int32)
    where[viable] = np.arange(len(viable))
    if weighted is not None:
        weighted = weighted[viable]
    rows, cache = {}, {}

    def neighbors(v, t):
        if (v, t) not in rows:
            x, y = edges[t]
            rows[v, t] = np.sort(y[x == v])
        return rows[v, t]

    total = 0
    for choice in product(*cover.values()):
        if len(set(choice)) != len(choice):
            continue
        assigned = dict(zip(cover, choice))
        if any(
            assigned[b] not in neighbors(u, t)
            for a, u in assigned.items()
            for b, t in q[a].items()
            if b in cover and a < b
        ):
            continue
        signatures = np.zeros(len(viable), dtype=np.uint16)
        for i, role in enumerate(rest):
            needs = tuple(sorted((assigned[b], t) for b, t in q[role].items() if b in cover))
            if (role, needs) not in cache:
                if sum(map(len, cache.values())) > 1 << 26:
                    raise Unsupported("storage limit")
                vs = min((neighbors(*pair) for pair in needs), key=len)
                vs = vs[domains[role][vs]]
                for pair in needs:
                    row = neighbors(*pair)
                    hits = np.searchsorted(row, vs)
                    vs = vs[hits < len(row)]
                    vs = vs[row[hits[hits < len(row)]] == vs]
                cache[role, needs] = where[vs]
            signatures[cache[role, needs]] |= 1 << i
        for v in choice:
            if where[v] >= 0:
                signatures[where[v]] = 0
        total += class_count(signatures, weighted, len(rest))
    return total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("dataset")
    parser.add_argument("trials", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    checks = {}
    for r in read(args.trials):
        if (
            r["ds"] == args.dataset
            and r["valid"] == "ok"
            and r["layout"] == "auto"
            and r["status"] == "OK"
            and (int(r["hot_keys"] or 0) or int(r["wraps"] or 0) or int(r["at_cap"] or 0))
        ):
            checks[key(r)] = r
    queries = {k: query(args.data / catalog[k]["path"]) for k in sorted(checks)}
    types = {t for q in queries.values() for adj in q.values() for t in adj.values()}
    n, base, full = graph(args.data / "exp" / (args.dataset + ".bin"), types)
    records = []
    for k, q in queries.items():
        r = checks[k]
        record = {name: r[name] for name in ("ds", "size", "rank", "q", "pos", "wraps", "at_cap")}
        try:
            start, end = count(n, base, q), count(n, full, q)
            expected = end - start
            record.update(initial=start, final=end, delta=expected)
            observed = int(r["pos"]) + (int(r["wraps"]) << 64)
            if int(r["at_cap"]):
                record["status"] = "per-update ceiling"
            else:
                assert observed == expected, (record, observed)
                record["status"] = "OK"
        except Unsupported as e:
            record["status"] = str(e)
        print(record, flush=True)
        records.append(record)
        write(
            args.output, records, "ds size rank q pos wraps at_cap initial final delta status".split()
        )


if __name__ == "__main__":
    main()
