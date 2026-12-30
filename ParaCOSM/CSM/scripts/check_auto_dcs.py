"""Exercise typed, projected and overlapping role domains against a tiny graph oracle."""

from itertools import combinations, permutations
import os
from pathlib import Path
import random
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


def verify(exe, root, seed, layout="auto"):
    rng = random.Random(seed)
    n = rng.randrange(3, 7)
    m = n + rng.randrange(1, 3)
    single = seed % 3 == 0
    projected = seed % 3 == 1
    classes = [0] if single else [0, 1, 2 if not projected else 20]
    labels = [rng.choice(classes) for _ in range(m)]
    labels[0] = classes[-1]
    edges = {(rng.randrange(v), v) for v in range(1, n)}
    if single and seed % 2:
        edges.update(e for e in combinations(range(n), 2) if rng.random() < 0.35)
    pattern = {e: (0 if projected else rng.randrange(1, 4)) for e in sorted(edges)}
    graph = {
        e: pattern.get(e, 0 if projected else rng.randrange(1, 4)) for e in combinations(range(m), 2)
    }
    pairs = list(graph)
    rng.shuffle(pairs)
    split = rng.randrange(0, len(pairs) // 2 + 1)
    state = {k: graph[k] for k in pairs[:split]}
    updates = pairs[split:] + pairs[:4]

    def vertices(k):
        return "".join(f"v {i} {labels[i]}\n" for i in range(k))

    def lines(seq):
        return "".join(f"e {i} {j} {graph[i, j]}\n" for i, j in seq)

    (root / "d").write_text(vertices(m) + lines(state))
    (root / "q").write_text(vertices(n) + lines(pattern))
    (root / "u").write_text(lines(updates))
    # Build candidate embeddings independently of all executor orders.
    maps = [
        p
        for p in permutations(range(m), n)
        if all(labels[p[i]] == labels[i] for i in range(n))
        and all(graph[tuple(sorted((p[i], p[j])))] == t for (i, j), t in pattern.items())
    ]

    def count():
        return sum(all(tuple(sorted((p[i], p[j]))) in state for i, j in pattern) for p in maps)

    def kind(e):
        i, j = e
        return sorted((labels[i], labels[j])), graph[e]

    relevant = [kind(e) for e in pattern]
    cap = [1, 7, 2**32 - 1][seed // 3 % 3]
    expected = []
    last, total = count(), 0
    for k, e in enumerate(updates):
        if e in state:
            continue
        state[e] = graph[e]
        if kind(e) in relevant:
            now = count()
            total += min(cap, now - last)
            expected.append(f"{k} {total} 0")
            last = now

    t = (16, 32)[seed % 2]
    algo = ("parallel_symbi", "parallel_turboflux", "parallel_newsp", "parallel_calig")[seed // 2 % 4]
    trace = root / "trace"
    trace.unlink(missing_ok=True)
    env = dict(os.environ, PCSM_SAFE_TRACE=str(trace), PCSM_SAFE_DCS=layout, PCSM_SAFE_VERIFY="1")
    log = subprocess.check_output(
        [
            exe,
            "-q",
            root / "q",
            "-d",
            root / "d",
            "-u",
            root / "u",
            "-a",
            algo,
            "-m",
            "safe_parallel",
            "-t",
            str(t),
            "--max-results",
            str(cap),
            "--report-initial",
            "0",
            "--auto-tuning",
            "0",
            "--print-prep",
            "0",
        ],
        text=True,
        timeout=20,
        env=env,
    )
    assert trace.read_text().splitlines() == expected, (seed, expected, trace.read_text(), log)
    return {k for k, v in re.findall(r"(factored|hot_keys|tiny_roles)=(\d+)", log) if int(v)}


if __name__ == "__main__":
    seen = set()
    with TemporaryDirectory() as tmp:
        for s in range(int(sys.argv[2]) if len(sys.argv) > 2 else 48):
            seen.update(verify(sys.argv[1], Path(tmp), s, sys.argv[3] if len(sys.argv) > 3 else "auto"))
    if len(sys.argv) <= 3 or sys.argv[3] in ("auto", "cost"):
        assert seen == {"factored", "hot_keys", "tiny_roles"}, seen
    print(f"PASS {s + 1} adaptive prefix checks")
