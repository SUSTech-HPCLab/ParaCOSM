"""Compare cost-based joins with a direct prefix enumerator, including cap and duplicates."""

from collections import defaultdict
from itertools import combinations
import os
from pathlib import Path
import random
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


def typed(tree, seed):
    rng = random.Random(seed)
    # The hubs have many edges of type 1. No other candidate has two.
    # Components share candidates and can require the very same new edge
    # in a non-injective intermediate product.
    pattern = [(0, i, 1) for i in (1, 2, 3)]
    if tree:
        pattern += [(1, 2, 2), (2, 3, 2), (2, 4, 3)]
    else:
        pattern = [(0, 1, 1), (1, 2, 2), (2, 3, 2), (0, 3, 1), (1, 4, 3), (0, 5, 1)]
    edges = []
    for x in range(192):
        edges.append((x % 2, x + 2, 1))
        if tree:
            edges.append((x + 2, (x + 2) % 192 + 2, 2))
        else:
            edges.append((x + 2, 200 + x % 24, 2))
        edges.append((x + 2, 300 + x, 3))
        if x % 3:
            edges.append((x + 2, 500 + x, 3))
    rng.shuffle(edges)
    edges.sort(key=lambda e: e[2] != 1 or rng.random() < 0.15)
    # Disjoint edges keep the multi-partition replay path active. Their
    # endpoints cannot satisfy the core constraints. Check every prefix.
    extra = [(700 + i // 170, 800 + i % 170, 3) for i in range(17000)]
    changes = edges[360:] + edges[:4] + edges[360:364] + extra
    rng.shuffle(changes)
    return [0] * 970, [0] * (1 + max(max(x, y) for x, y, _ in pattern)), pattern, edges[:360], changes


def dense(seed):
    rng = random.Random(seed)
    labels = [0, 1, 0, 2, 3, 4]
    pattern = [(i, j, 0) for i, j in combinations(range(6), 2) if (i, j) != (0, 2)]
    colors = [i // 13 for i in range(65)]
    edges = [(i, j, 0) for i, j in combinations(range(65), 2)
             if colors[i] != colors[j] and rng.random() < 0.84]
    rng.shuffle(edges)
    return colors, labels, pattern, edges[:-5], edges[-5:] + edges[-1:]


def oracle(data, cap):
    colors, labels, pattern, base, changes = data
    rows = defaultdict(set)
    back = [[] for _ in labels]
    for i, j, slot in pattern:
        back[max(i, j)].append((min(i, j), slot))

    def add(u, v, t):
        rows[u, t, colors[v]].add(v)
        rows[v, t, colors[u]].add(u)

    def count(path):
        d = len(path)
        choices = set.intersection(*(rows[path[i], t, labels[d]] for i, t in back[d]))
        choices.difference_update(path)
        if d + 1 == len(labels):
            return len(choices)
        return sum(count(path + (v,)) for v in choices)

    def total():
        return sum(count((x,)) for x in range(min(700, len(colors))) if colors[x] == labels[0])

    for e in base:
        add(*e)
    last, running = total(), 0
    for j, (u, v, t) in enumerate(changes):
        if v in rows[u, t, colors[v]]:
            continue
        add(u, v, t)
        if u < 700:
            now = total()
            running += min(cap, now - last)
            last = now
        yield f"{j} {running} 0"


def graph(labels, edges):
    return "".join(f"v {i} {l}\n" for i, l in enumerate(labels)) + "".join(
        f"e {u} {v} {t}\n" for u, v, t in edges
    )


def check(exe, root, data, kernel, cap, threads, expected=None, uses_window=None, sliced=False, cached=False):
    colors, labels, pattern, base, changes = data
    (root / "d").write_text(graph(colors, base))
    (root / "q").write_text(graph(labels, pattern))
    (root / "u").write_text(graph([], changes))
    if expected is None:
        expected = list(oracle(data, cap))
    trace = root / "trace"
    for algo in ("parallel_turboflux", "parallel_symbi", "parallel_newsp", "parallel_calig"):
        trace.unlink(missing_ok=True)
        env = dict(os.environ, PCSM_SAFE_TRACE=str(trace), PCSM_SAFE_VERIFY="1", PCSM_SAFE_DCS="cost")
        log = subprocess.check_output(
            [exe, "-q", root / "q", "-d", root / "d", "-u", root / "u", "-a", algo,
             "-m", "safe_parallel", "-t", str(threads), "--max-results", str(cap),
             "--report-initial", "0", "--auto-tuning", "0", "--print-prep", "0"],
            env=env, text=True, timeout=30,
        )
        assert kernel in log, log
        if cached:
            assert int(re.search(r"\bcached_endpoints=(\d+)", log)[1]) > 0, log
        if sliced:
            assert int(re.search(r"\bslices=(\d+)", log)[1]) > 1, log
        if uses_window is not None:
            assert (int(re.search(r"\bjoins=(\d+)", log)[1]) > 0) == uses_window, log
        got = trace.read_text().splitlines()
        assert len(got) == len(expected), (len(got), len(expected), log)
        for a, b in zip(got, expected):
            assert a == b, (a, b, log)
    print("PASS", kernel, threads, cap)


def window_boundary(exe, root, width):
    # Complete six-partite graph except for the edge between two singleton
    # parts. That insertion adds width**4 matches. A 65th candidate must
    # discard the local window and let DFS compute the entire answer.
    labels = list(range(6))
    colors = [0, 1] + [i for i in labels[2:] for _ in range(width)]
    pattern = [(i, j, 0) for i, j in combinations(labels, 2)]
    base = [(i, j, 0) for i, j in combinations(range(len(colors)), 2)
            if colors[i] != colors[j] and j > 1]
    data = colors, labels, pattern, base, [(0, 1, 0)]
    check(exe, root, data, "dense=1", 2**32 - 1, 16, [f"0 {width**4} 0"], width <= 64)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        for width in (64, 65):
            window_boundary(sys.argv[1], Path(tmp), width)
        for seed, cap, team in [(27, 7, 16), (83, 2**32 - 1, 32)]:
            for tree in (True, False):
                check(sys.argv[1], Path(tmp), typed(tree, seed),
                      "algorithm=quotient" if tree else "algorithm=separator", cap, team)
            check(sys.argv[1], Path(tmp), dense(seed), "dense=1", cap, team)
