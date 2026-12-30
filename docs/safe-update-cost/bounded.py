"""Explore alternative order calibration, outside the primary matrix."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from analyze import COLUMNS, ENGINES, TEAMS, audit, catalog, key, ok, read, results, sample, validate, write
import matrix
import repeat

MODES = ("cost", "bounded")


def choose(groups):
    # Freeze this selection before the end of the primary sweep. For each
    # graph, take the largest 32-thread gain/loss without a bitset join and
    # any new 16-thread timeouts. Repeated files get one measurement.
    selected = {}
    for ds in ("LJ", "AZ"):
        changes = []
        for k, g in sorted(groups.items()):
            if k[0] != ds or k[2] >= 60 or sample(k) != "evaluation":
                continue
            if any(ok(g[a, "auto", "16"]) and not ok(g[a, "cost", "16"]) for a in ENGINES):
                selected.setdefault(catalog[k]["sha256"], k)
            if any(not ok(r) for r in g.values()) or any(int(r["joins"] or 0) for r in g.values()):
                continue
            diff = sum(float(g[a, "cost", "32"]["ms"]) - float(g[a, "auto", "32"]["ms"])
                       for a in ENGINES)
            changes.append((diff, k))
        for _, k in (min(changes), max(changes)):
            selected.setdefault(catalog[k]["sha256"], k)
    return list(selected.values())


def calibration_cases(groups):
    # All repeated files with packed DCS, no window joins and an answer
    # at 32 threads for both engines. Keep one copy per query content.
    selected = {}
    for k, a in sorted(repeat.choose(groups)):
        g = groups[k]
        if all(ok(g[alg, "cost", "32"]) and g[alg, "cost", "32"]["strategy"] == "bits"
               and int(g[alg, "cost", "32"]["joins"]) == 0 for alg in ENGINES):
            selected.setdefault(catalog[k]["sha256"], k)
    return sorted(selected.values(), key=lambda k: -sum(float(r["wall"]) for r in groups[k].values()))


def check(rows, groups, dest, calibration=False):
    name = "calibration" if calibration else "bounded"
    modes = ("cost", "paired") if calibration else MODES
    inputs = calibration_cases(groups) if calibration else choose(groups)
    assert len(rows) == len(inputs) * 24
    by_cfg = {}
    for r in rows:
        k, a, t, v = key(r), r["algorithm"], r["threads"], r["layout"]
        assert validate(r, seconds=12) in ("OK", "TIMEOUT")
        if ok(r):
            assert {results(s) for s in groups[k].values() if ok(s)} == {results(r)}
        cfg = k, a, t, v, int(r["rep"])
        assert cfg not in by_cfg
        by_cfg[cfg] = r
    summary = []
    for k in inputs:
        for a in ENGINES:
            for t in TEAMS:
                r = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], algorithm=a, threads=t)
                for v in modes:
                    cell = [by_cfg[k, a, t, v, rep] for rep in range(3)]
                    r[v + "_ok"] = sum(map(ok, cell))
                    for m in ("ms", "search", "fallbacks"):
                        r[v + "_" + m] = median(float(s[m]) for s in cell) if all(map(ok, cell)) else ""
                summary.append(r)
    write(dest / (name + "-summary.csv"), summary)


def main():
    parser = argparse.ArgumentParser()
    for arg in ("data", "exe", "trials", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--calibration", action="store_true")
    args = parser.parse_args()
    groups = audit(read(args.trials), partial=not args.calibration)
    name = "calibration" if args.calibration else "bounded"
    modes = ("cost", "paired") if args.calibration else MODES
    layouts = {args.out / mode: mode for mode in modes}
    versions = []
    for folder in layouts:
        folder.mkdir(parents=True, exist_ok=True)
        versions.append((folder, args.exe, matrix.digest(args.exe)))
    matrix.opts = SimpleNamespace(data=args.data, resident=False, mode="safe_parallel",
                                  limit=0, seconds=12, layouts=layouts)
    inputs = calibration_cases(groups) if args.calibration else choose(groups)
    print("selection", inputs, flush=True)

    def lane(i):
        for j, k in enumerate(inputs):
            if (j % 4 if args.calibration else 1) == i:
                run(2 * i, j, k)

    def run(node, j, k):
        for rep in range(3):
            for i, a in enumerate(ENGINES[::(-1)**((rep + j) % 2)]):
                for b, t in enumerate((16, 32)[::(-1)**((rep + i) % 2)]):
                    for version in versions[::(-1)**((rep + j + i + b) % 2)]:
                        matrix.run(node, catalog[k], a, t, rep, {}, version)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    rows = []
    for folder in layouts:
        for p in folder.glob("*.json"):
            r = json.loads(p.read_text())
            assert r["layout"] == layouts[folder] and r["sha256"] == catalog[key(r)]["sha256"]
            rows.append(r)
    rows.sort(key=lambda r: (key(r), r["algorithm"], r["threads"], r["rep"], r["layout"]))
    write(args.out / (name + ".csv"), rows, COLUMNS)
    check(read(args.out / (name + ".csv")), groups, args.out, args.calibration)


if __name__ == "__main__":
    main()
