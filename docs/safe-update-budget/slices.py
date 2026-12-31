"""Interleave identical builds with and without the marginal slice decision."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace
import sys

from analyze import compare, RINGS, TEAMS, EXTRA, prior, key, read, write, catalog
from sweep import matrix

VERSIONS = ("manual", "automatic")


def cohort():
    return sorted(key(r) for r in read(RINGS / "trials.csv")
                  if r["variant"] == "work" and r["algorithm"] == "tf" and r["threads"] == "32"
                  and r["ds"] == "LS" and r["kernel"] == "quotient" and int(r["slices"]) > 1)


def measure(data, root, repeats):
    configs = []
    for v in VERSIONS:
        dest = root / ("slice-" + v)
        dest.mkdir(exist_ok=True)
        configs.append((dest, root / v, matrix.digest(root / v)))
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0, seconds=10,
                                  layouts={c[0]: "cost" for c in configs}, spare=True)
    for rep in range(repeats):
        for i, k in enumerate(cohort()):
            for t in (16, 32)[::(-1)**(i+rep)]:
                for config in configs[::(-1)**(i+rep+int(t==32))]:
                    matrix.run(4, catalog[k], "tf", t, rep, {}, config)


def export(root, dest):
    rows = []
    for v in VERSIONS:
        for p in (root / ("slice-" + v)).glob("*.json"):
            r = json.loads(p.read_text())
            rows.append(dict(r, variant=v))
    rows.sort(key=lambda r: (key(r), r["rep"], r["threads"], r["variant"]))
    write(dest, rows, list(dict.fromkeys(prior.FIELDS + EXTRA)))


def report(rows, dest, repeats):
    groups = defaultdict(dict)
    hashes = defaultdict(set)
    expected = {key(r): prior.signature(r) for r in read(RINGS / "trials.csv")
                if r["variant"] == "work" and r["status"] == "OK" and r["ds"] == "LS"}
    for r in rows:
        v, k, t = r["variant"], key(r), r["threads"]
        assert r["sha256"] == catalog[k]["sha256"] and r["algorithm"] == "tf" and r["node"] == "4"
        assert r["layout"] == "cost" and prior.validate(r, seconds=10) == "OK"
        assert prior.signature(r) == expected[k]
        assert v in VERSIONS and t in TEAMS
        hashes[v].add(r["binary"])
        g = groups[k, t, int(r["rep"])]
        assert v not in g
        g[v] = r
    assert len(groups) == len(cohort()) * len(TEAMS) * repeats
    assert all(len(s) == 1 for s in hashes.values())
    out = []
    for t in TEAMS:
        pairs = [(groups[k, t, i]["manual"], groups[k, t, i]["automatic"])
                 for k in cohort() for i in range(repeats)]
        centers = [tuple({f: median(float(groups[k, t, i][v][f] or 0) for i in range(repeats))
                          for f in prior.METRICS} for v in VERSIONS) for k in cohort()]
        changed = [(x, y) for x, y in pairs if x["slices"] != y["slices"]]
        for group, subset in (("all", pairs), ("different_max", changed), ("file_median", centers)):
            out.append(dict(threads=t, group=group, **compare(subset)))
            print(t, group, len(subset), out[-1]["ms_ratio"], out[-1]["search_ratio"])
    write(dest, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.data:
        measure(args.data, args.root, args.repeats)
    if args.root:
        export(args.root, args.out / "slice-trials.csv")
    report(read(args.out / "slice-trials.csv"), args.out / "slices.csv", args.repeats)
