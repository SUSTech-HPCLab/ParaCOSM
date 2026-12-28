"""Enumerate tiny components independently, then replicate their insertion streams.
This forces the production warmup, parallel replay and full row verification.
"""

from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import random
import re
import subprocess
import sys


def example(seed):
    rng = random.Random(77129 + seed)
    typed = seed % 2 == 0
    n = 4 + seed // 2 % 4 if typed else 8 + seed // 2 % 3
    labels = [0] * (n + 2) if typed else [rng.randrange(4) for _ in range(n + 2)]

    def label():
        return rng.choice([0, 1, 65]) if typed else 0

    query = {(rng.randrange(i), i): label() for i in range(1, n)}
    query[0, 1] = 1 if typed else 0
    if seed % 3:
        other = [e for e in combinations(range(n), 2) if e not in query]
        query[rng.choice(other)] = label()
    graph = dict(query)
    for e in combinations(range(n + 2), 2):
        if rng.random() < 0.36:
            graph.setdefault(e, label())
    edges = list(graph)
    rng.shuffle(edges)
    base = edges[: len(edges) // 4]
    updates = edges[len(edges) // 4 :]

    def signature(e):
        i, j = e
        return (min(labels[i], labels[j]), max(labels[i], labels[j]), graph[e])

    rel = {signature(e) for e in query}
    state = {e: graph[e] for e in base}
    back = [[(j, query[j, i]) for j in range(i) if (j, i) in query] for i in range(n)]

    # Follow the construction order, enumerate all unused vertices.
    # No adjacency index, search order selection or replay.
    def count(path=()):
        i = len(path)
        if i == n:
            return 1
        return sum(
            count(path + (v,))
            for v, l in enumerate(labels)
            if l == labels[i]
            and v not in path
            and all(state.get((min(v, path[j]), max(v, path[j]))) == edge for j, edge in back[i])
        )

    before = count()
    changes = []
    for e in updates:
        state[e] = graph[e]
        after = count()
        changes.append(after - before if signature(e) in rel else None)
        if changes[-1] is None:
            assert after == before
        before = after
    assert before and any(x for x in changes)
    return n, labels, query, graph, base, updates, changes


def check(exe, root, seed):
    n, labels, query, graph, base, updates, changes = example(seed)
    copies = 1 + 9000 // sum(x is not None for x in changes)

    def vertices(ls):
        return "".join(f"v {i} {label}\n" for i, label in enumerate(ls))

    def row(k, e):
        offset = k * len(labels)
        a, b = e
        if (k + seed) % 2:
            a, b = b, a
        return f"e {a + offset} {b + offset} {graph[e]}\n"

    (root / "q").write_text(vertices(labels[:n]) + "".join(row(0, e) for e in query))
    hole = "v 400000 0\n" if seed in (1, 3) else ""
    (root / "d").write_text(
        vertices(labels * copies) + hole + "".join(row(k, e) for k in range(copies) for e in base)
    )
    events = [(j, k) for j in range(len(updates)) for k in range(copies)]
    if seed % 4 >= 2:
        events.sort(key=lambda x: x[1])
    records = [row(k, updates[j]) for j, k in events]
    (root / "u").write_text("".join(records + records[:13]))
    chosen = 0
    for t, cap in ((16, 4294967295), (32, 4294967295), (32, 1), (16, 7)):
        trace = root / "trace"
        trace.unlink(missing_ok=True)
        cmd = [
            exe,
            "-q",
            root / "q",
            "-d",
            root / "d",
            "-u",
            root / "u",
            "-a",
            "parallel_graphflow",
            "-m",
            "safe_parallel",
            "-t",
            str(t),
            "--max-results",
            str(cap),
            "--auto-tuning",
            "0",
            "--print-prep",
            "0",
            "--report-initial",
            "0",
        ]
        log = subprocess.check_output(
            cmd,
            text=True,
            timeout=90,
            env=dict(
                os.environ,
                PCSM_SAFE_VERIFY="1",
                PCSM_SAFE_TRACE=str(trace),
                OMP_DYNAMIC="FALSE",
                OMP_WAIT_POLICY="PASSIVE",
            ),
        )
        count = 0
        with trace.open() as f:
            for pos, (j, k) in enumerate(events):
                if changes[j] is None:
                    continue
                count += min(changes[j], cap)
                line = f.readline().strip()
                if line != f"{pos} {count} 0":
                    raise AssertionError((seed, t, cap, pos, line, count))
            assert not f.readline()
        assert f"{count} positive matches." in log.splitlines()
        chosen += int(re.search(r" alternate=(\d+)", log).group(1))
    return chosen


def typed_rows(exe, root):
    # Exactly 32 relevant neighbours fit in the staged row. The 33rd
    # exercises the second pass. Types 1 and 65 collide in the filter.
    (root / "q").write_text("v 0 0\nv 1 1\nv 2 2\ne 0 1 1\ne 0 2 2\n")
    labels, edges, updates, expected = [], [], [], []
    positive = 0
    for i in range(8800):
        n = (1, 32, 33, 48)[i % 4]
        center = len(labels)
        leaves = range(center + 1, center + n + 1)
        target = center + n + 2
        labels.extend([0] + [1] * (n + 1) + [2])
        edges.extend(f"e {center} {v} 1\n" for v in leaves)
        edges.append(f"e {center} {target - 1} 65\n")
        updates.append(f"e {target} {center} 2\n")
        positive += n
        expected.append(f"{i} {positive} 0")
    (root / "d").write_text("".join(f"v {i} {label}\n" for i, label in enumerate(labels)) + "".join(edges))
    (root / "u").write_text("".join(updates))
    for t in (16, 32):
        trace = root / "trace"
        trace.unlink(missing_ok=True)
        env = dict(os.environ, PCSM_SAFE_TRACE=str(trace), OMP_DYNAMIC="FALSE", OMP_WAIT_POLICY="PASSIVE")
        # Row staging only applies when unused rows may be pruned.
        env.pop("PCSM_SAFE_VERIFY", None)
        cmd = [
            exe,
            "-q",
            root / "q",
            "-d",
            root / "d",
            "-u",
            root / "u",
            "-a",
            "parallel_graphflow",
            "-m",
            "safe_parallel",
            "-t",
            str(t),
            "--auto-tuning",
            "0",
            "--report-initial",
            "0",
        ]
        log = subprocess.check_output(cmd, text=True, timeout=90, env=env)
        assert trace.read_text().splitlines() == expected
        assert f"{positive} positive matches." in log.splitlines()
    print("2 staged typed row checks OK")


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        selected = [
            check(sys.argv[1], Path(folder), i)
            for i in range(int(sys.argv[2]) if len(sys.argv) > 2 else 24)
        ]
        print(
            len(selected) * 4,
            "checks OK, selections typed / unlabelled",
            sum(selected[::2]),
            sum(selected[1::2]),
        )
        typed_rows(sys.argv[1], Path(folder))
