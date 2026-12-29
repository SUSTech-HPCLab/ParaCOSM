"""Compare batch3 to exhaustive enumeration on 36 small insertion streams."""

from pathlib import Path
from itertools import combinations, permutations
import os
import sys
import random
import subprocess
import re
from tempfile import TemporaryDirectory


def check_seed(root, seed):
    rng = random.Random(seed)
    n = 3 + seed % 4
    labels = [rng.randrange(1 + (seed // 2) % 3) for i in range(n + 2)]
    all_edges = list(combinations(range(len(labels)), 2))
    rng.shuffle(all_edges)
    labeled = seed % 3 == 1
    es = {e: rng.randint(0, int(labeled)) for e in all_edges}
    q = [(i, i + 1) for i in range(n - 1)]
    if (seed // 4) % 3:
        q.append((0, n - 1))
    if (seed // 4) % 3 == 2 and n >= 4:
        q.append((0, 2))
    start = len(es) // 3

    def verts(k):
        return "".join(f"v {i} {labels[i]}\n" for i in range(k))

    def edges(group):
        return "".join(f"e {i} {j} {es[i, j]}\n" for i, j in group)

    (root / "q").write_text(verts(n) + edges(q))
    (root / "d").write_text(verts(n + 2) + edges(all_edges[:start]))
    (root / "u").write_text(edges(all_edges[start:]))

    def count(k):
        present = set(all_edges[:k])
        return sum(
            all(labels[m[i]] == labels[i] for i in range(n))
            and all(
                (z := tuple(sorted((m[i], m[j])))) in present and es[z] == es[i, j]
                for i, j in q
            )
            for m in permutations(range(len(labels)), n)
        )

    expected = count(len(es)) - count(start)
    for a in ["turboflux", "symbi", "calig", "graphflow"]:
        t = 16 if seed % 2 else 32
        try:
            r = subprocess.run(
                [
                    sys.argv[1],
                    "-d",
                    root / "d",
                    "-u",
                    root / "u",
                    "-q",
                    root / "q",
                    "-a",
                    "parallel_" + a,
                    "-m",
                    "batch3",
                    "--report-initial",
                    "0",
                    "-t",
                    str(t),
                    "--auto-tuning",
                    "0",
                ],
                text=True,
                capture_output=True,
                timeout=8,
                env=dict(os.environ, OMP_WAIT_POLICY="PASSIVE", OMP_NUM_THREADS=str(t)),
            )
            actual = re.search(r"(\d+) positive matches\.", r.stdout)
            actual = (
                int(actual[1])
                if r.returncode == 0 and actual
                else "err" + str(r.returncode)
            )
        except subprocess.TimeoutExpired:
            actual = "timeout"
        print(
            seed,
            n,
            t,
            a,
            expected,
            actual,
            "PASS" if actual == expected else "FAIL",
            flush=True,
        )
        if actual != expected:
            raise AssertionError((seed, a, expected, actual))


if __name__ == "__main__":
    with TemporaryDirectory() as td:
        for seed in range(36):
            check_seed(Path(td), seed)
