"""Closed-form prefix oracles for the optional replay summaries."""

from pathlib import Path
import os
import random
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


def two_hop():
    # Count A-B-A-C, excluding the immediate return to the first A.
    labels = [20] * 150 + [1] * 120 + [3] * 50
    rng = random.Random(3240)
    edges = [(u, v, 0) for u in range(150) for v in range(150, 320) if rng.random() < 0.7]
    rng.shuffle(edges)
    # Four distinct, forced leaves keep the same formula on a
    # longer query. All these edges are present before replay starts.
    labels += [4, 5, 6, 7]
    edges[:0] = [(c, leaf, 0) for c in range(270, 320) for leaf in range(320, 324)]
    adj = [[] for _ in labels]
    degree = [0] * 150

    def apply(u, v, _):
        if v >= 320:
            return 0
        if v >= 270:
            degree[u] += 1
            return sum(len(adj[w]) - 1 for w in adj[u])
        change = sum(degree[w] + degree[u] for w in adj[v])
        adj[v].append(u)
        adj[u].append(v)
        return change

    q = [(0, 1, 0), (1, 2, 0), (2, 3, 0)] + [(3, i, 0) for i in range(4, 8)]
    query = [20, 1, 20, 3, 4, 5, 6, 7], q
    return labels, edges, apply, query, "arms"


def spoke_join(k):
    # One centre has a weighted spoke. k other ordered spokes
    # each require both centres and must avoid the weighted one.
    n = 4500
    labels = [0] * (2 + 3 * n)
    edges = []
    for i in range(2, n + 2):
        edges.extend([(0, i, 1), (1, i, 2), (i, n + i, 3), (i, 2 * n + i, 3)])
    random.Random(k).shuffle(edges)
    mask, degree = [0] * (n + 2), [0] * (n + 2)
    common = total = weight = overlap = 0

    def apply(u, v, label):
        nonlocal common, total, weight, overlap
        if label == 3:
            degree[u] += 1
            weight += mask[u] & 1
            overlap += mask[u] == 3
        else:
            mask[v] |= label
            if label == 1:
                weight += degree[v]
            if mask[v] == 3:
                common += 1
                overlap += degree[v]
        extra = other = 1
        for j in range(k):
            extra *= max(common - 1 - j, 0)
            other *= max(common - j, 0)
        previous = total
        total = overlap * extra + (weight - overlap) * other
        return total - previous

    q = [(0, 2, 1), (2, 3, 3)] + [(u, i, u + 1) for u in (0, 1) for i in range(4, k + 4)]
    return labels, edges, apply, ([0] * (k + 4), q), "weighted"


def heavy_first():
    # One fixed A centre has every B neighbour and a single D leaf.
    # An incoming B-C closes a triangle iff A-C has already arrived.
    labels = [20] + [1] * 2048 + [2] * 321 + [3]
    edges = [(0, i, 0) for i in range(1, 2049)] + [(0, len(labels) - 1, 0)]
    rng = random.Random(5901)
    batches = []
    for c in range(2049, 2370):
        batches.append((0, c, 0))
        batches.extend((b, c, 0) for b in rng.sample(range(1, 2049), 56))
    rng.shuffle(batches)
    edges.extend(batches)
    degree, active = [0] * len(labels), set()

    def apply(u, v, _):
        if not (2049 <= v < 2370):
            return 0
        if u == 0:
            active.add(v)
            return degree[v]
        degree[v] += 1
        return int(v in active)

    query = [20, 1, 2, 3], [(0, 1, 0), (1, 2, 0), (0, 2, 0), (0, 3, 0)]
    return labels, edges, apply, query, "priority"


def branched_cycle(length, overlap=False):
    # Distinct labels make each arm independent once the cut vertex
    # is fixed. Recount each changed component directly after insertion.
    rng = random.Random(length)
    pattern = [20] + list(range(1, 9))
    if overlap:
        pattern[7] = pattern[1]
    q = [(i, i + 1, 0) for i in range(length - 1)] + [(0, length - 1, 0), (0, length, 0)]
    q += [(i, i + 1, 0) for i in range(length, len(pattern) - 1)]
    groups, labels, edges, owner = [], [], [], []
    for block in range(10):
        parts = []
        for i, label in enumerate(pattern):
            if overlap and i == 7:
                parts.append(parts[1])
                continue
            size = 42 if i in (1, 2, 7, 8) else 2
            parts.append(range(len(labels), len(labels) + size))
            labels.extend([label] * size)
            owner.extend([block] * size)
        groups.append(parts)
        for a, b, _ in q:
            edges.extend((i, j, 0) for i in parts[a] for j in parts[b] if rng.random() < 0.87)
    rng.shuffle(edges)
    outs = [set() for _ in labels]
    totals = [0] * len(groups)
    end_degree = [0] * len(labels)

    def apply(u, v, _):
        outs[u].add(v)
        block = owner[u]
        layers = groups[block]
        # Count backwards from the end of the chain.
        if labels[v] == pattern[8]:
            end_degree[u] += 1
        values = {x: end_degree[x] for x in layers[7]}
        for i in range(6, length - 1, -1):
            values = {x: sum(values[y] for y in outs[x]) for x in layers[i]}
        now = 0
        for root in layers[0]:
            ways = {x: 1 for x in layers[length - 1] if x in outs[root]}
            for i in range(length - 2, 0, -1):
                ways = {x: sum(ways.get(y, 0) for y in outs[x]) for x in layers[i]}
            now += sum(ways.get(y, 0) for y in outs[root]) * sum(values.get(y, 0) for y in outs[root])
            if overlap:
                # Remove products where the first cycle role and the
                # penultimate chain role use the very same vertex.
                paths = {root: 1}
                for i in range(length, 7):
                    paths = {
                        y: sum(n for x, n in paths.items() if y in outs[x]) for y in layers[i]
                    }
                for x, n in paths.items():
                    now -= n * sum(ways[y] * end_degree[y] for y in outs[x] & outs[root])
        prev, totals[block] = totals[block], now
        return now - prev

    return labels, edges, apply, (pattern, q), "arms" if length == 3 else "ring"


def run(exe, root, case):
    labels, edges, apply, (pattern, query), feature = case
    cut = len(edges) // 5

    def vertices(ls):
        return "".join(f"v {i} {label}\n" for i, label in enumerate(ls))

    def lines(es):
        return "".join(f"e {u} {v} {label}\n" for u, v, label in es)

    (root / "d").write_text(vertices(labels) + lines(edges[:cut]))
    (root / "q").write_text(vertices(pattern) + lines(query))
    # Reversed duplicates include a hub entry far beyond the inline
    # predecessor scan. They must not change the graph or prefix trace.
    repeated = edges[:13] + edges[cut : cut + 7]
    repeated += [e for e in edges[cut:] if e[0] == 0][:5]
    (root / "u").write_text(lines(edges[cut:]) + lines([(v, u, label) for u, v, label in repeated]))
    deltas = [apply(*e) for e in edges][cut:]
    assert len(deltas) > 8192
    for threads, algo, cap in ((16, "parallel_symbi", 19), (32, "parallel_turboflux", 2**32 - 1)):
        trace = root / "log"
        trace.unlink(missing_ok=True)
        env = dict(os.environ, PCSM_SAFE_TRACE=str(trace), PCSM_SAFE_DCS="auto", PCSM_SAFE_VERIFY="1")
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
                str(threads),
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
            timeout=40,
            env=env,
        )
        fields = dict(re.findall(r"(\w+)=(\S+)", log))
        assert int(fields[feature]) and int(fields["partitions"]) > 1, log
        assert int(fields["applied"]) == len(deltas), log
        tally = 0
        records = trace.read_text().splitlines()
        assert len(records) == len(deltas), log
        for j, delta in enumerate(deltas):
            tally += delta if cap == 2**32 - 1 else min(delta, cap)
            assert records[j] == f"{j} {tally} 0", (j, tally, records[j], log)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        for case in (
            two_hop(),
            spoke_join(2),
            spoke_join(3),
            heavy_first(),
            branched_cycle(3),
            branched_cycle(4),
            branched_cycle(3, overlap=True),
        ):
            run(sys.argv[1], Path(tmp), case)
    print("PASS arm, weighted intersection and prioritized replay checks")
