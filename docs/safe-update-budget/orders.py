"""Isolate the paired work budget on the previous slow cyclic search tail."""
import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from analyze import compare, RINGS, ENGINES, EXTRA, prior, key, read, write, catalog
from sweep import matrix

POLICIES = ("alternating", "automatic")
REPS = 3


def cohort():
    observations = defaultdict(list)
    for r in read(RINGS / "trials.csv"):
        if (r["variant"] == "work" and r["threads"] == "32"
                and r["ds"] == "LJ" and r["kind"] == "cyclic"):
            observations[key(r)].append(float(r["search"] or 0))
    # At least one answer and either heterogeneous completion or >4s
    # search for all four engines. Never use a new measurement to select.
    return sorted(k for k, times in observations.items()
                  if max(times) and (not min(times) or min(times) > 4000))


def measure(data, root, out):
    configs = []
    for name in POLICIES:
        folder = root / ("orders-" + name)
        folder.mkdir(exist_ok=True)
        configs.append((folder, root / name, matrix.digest(root / name)))
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                  seconds=12, layouts={c[0]: "cost" for c in configs}, spare=True)
    for rep in range(REPS):
        for i, k in enumerate(cohort()):
            for j, a in enumerate(ENGINES):
                for cfg in configs[::(-1)**(rep + i + j)]:
                    matrix.run(0, catalog[k], a, 32, rep, {}, cfg)
    rows = []
    for name, (folder, _, _) in zip(POLICIES, configs):
        for p in sorted(folder.glob("*.json")):
            rows.append(dict(json.loads(p.read_text()), variant=name))
    write(out / "order-trials.csv", rows, list(dict.fromkeys(prior.FIELDS + EXTRA)))


def report(dest):
    expected = {key(r): prior.signature(r) for r in read(RINGS / "trials.csv")
                if r["variant"] == "work" and r["status"] == "OK" and r["ds"] == "LJ"}
    hashes = defaultdict(set)
    groups = defaultdict(dict)
    cases = cohort()
    for r in read(dest / "order-trials.csv"):
        k, v, a = key(r), r["variant"], r["algorithm"]
        assert r["sha256"] == catalog[k]["sha256"] and r["node"] == "0" and r["threads"] == "32"
        assert r["layout"] == "cost" and prior.validate(r, seconds=12) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert prior.signature(r) == expected[k]
        hashes[v].add(r["binary"])
        g = groups[k, a, v]
        assert int(r["rep"]) not in g
        g[int(r["rep"])] = r
    assert set(groups) == set(product(cases, ENGINES, POLICIES))
    assert all(set(g) == set(range(REPS)) for g in groups.values())
    assert all(len(h) == 1 for h in hashes.values())
    result = []
    for case, alg in product([*cases, None], [*ENGINES, "all"]):
        pool = [(k, a) for k, a in product(cases, ENGINES)
                if case in (None, k) and alg in (a, "all")]
        summary = dict(size=case[1] if case else "all", rank=case[2] if case else "all",
                       q=catalog[case]["q"] if case else "all", algorithm=alg, total=len(pool) * REPS)
        centers = {}
        for v in POLICIES:
            done = [r for k, a in pool for r in groups[k, a, v].values() if r["status"] == "OK"]
            summary[v + "_ok"] = len(done)
            summary[v + "_fallbacks"] = sum(int(r["fallbacks"]) for r in done)
            for k, a in pool:
                g = groups[k, a, v].values()
                if all(r["status"] == "OK" for r in g):
                    centers[k, a, v] = {f: median(float(r[f] or 0) for r in g) for f in prior.METRICS}
        pairs = [tuple(centers[k, a, v] for v in POLICIES) for k, a in pool
                 if all((k, a, v) in centers for v in POLICIES)]
        result.append(dict(**summary, **compare(pairs)))
        if alg == "all":
            print(case, len(pairs), *(summary[v + "_ok"] for v in POLICIES),
                  result[-1]["ms_ratio"], result[-1]["search_ratio"])
    write(dest / "orders.csv", result)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    p.add_argument("--data", type=Path)
    p.add_argument("--root", type=Path)
    args = p.parse_args()
    if args.data:
        measure(args.data, args.root, args.dest)
    report(args.dest)
