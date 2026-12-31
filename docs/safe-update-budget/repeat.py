"""Matched interleaved reruns. Sample by prior cost, with no candidate timing input."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from analyze import compare, RINGS, EXTRA, DATASETS, SOURCES, ENGINES, TEAMS, prior, key, read, write, catalog
from sweep import matrix


def choose():
    # Two cost quantiles of the fully observed population in every cell.
    rows = defaultdict(list)
    for row in read(RINGS / "trials.csv"):
        if row["variant"] == "work" and row["status"] == "OK":
            rows[key(row)].append(float(row["ms"]))
    cells = defaultdict(list)
    for k, times in rows.items():
        if len(times) == len(ENGINES) * len(TEAMS):
            cells[k[:2]].append((sum(times), k))
    assert len(cells) == 20
    cases = []
    for cell in sorted(cells):
        items = sorted(cells[cell])
        for percent in (50, 90):
            cases.append(items[percent * len(items) // 100][1])
    assert len(set(cases)) == 40
    return cases


def measure(data, root, dest):
    configs = {}
    for v, exe in zip(SOURCES, ("before", "release")):
        folder = root / ("repeat-" + v)
        folder.mkdir(exist_ok=True)
        configs[v] = folder, root / exe, matrix.digest(root / exe)
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0, seconds=6,
                                  layouts={c[0]: "cost" for c in configs.values()})
    cases = choose()

    def lane(i):
        for j, k in enumerate(cases[i::4]):
            for rep in range(3):
                for h, a in enumerate(ENGINES):
                    shift = i + j + h + rep
                    for m, t in enumerate((16, 32)[::(-1)**shift]):
                        for v in SOURCES[::(-1)**(shift + m)]:
                            matrix.run(2*i, catalog[k], a, t, rep, {}, configs[v])

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    rows = []
    for v, (folder, _, _) in configs.items():
        for p in sorted(folder.glob("*.json")):
            rows.append(dict(json.loads(p.read_text()), variant=v))
    write(dest / "repeat-trials.csv", rows, list(dict.fromkeys(prior.FIELDS + EXTRA)))


def report(dest):
    expected = {key(r): prior.signature(r) for r in read(RINGS / "trials.csv")
                if r["variant"] == "work" and r["status"] == "OK"}
    hashes = {r["variant"]: r["binary"] for r in read(dest / "trials.csv")}
    loc = {k: str(2 * (i % 4)) for i, k in enumerate(choose())}
    groups = defaultdict(dict)
    for r in read(dest / "repeat-trials.csv"):
        k, a, t, v = key(r), r["algorithm"], r["threads"], r["variant"]
        assert r["sha256"] == catalog[k]["sha256"] and loc[k] == r["node"]
        assert r["binary"] == hashes[v] and r["layout"] == "cost"
        assert prior.validate(r) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert prior.signature(r) == expected[k]
        g = groups[k, a, t, v]
        assert r["rep"] not in g
        g[r["rep"]] = r
    assert set(groups) == set(product(loc, ENGINES, TEAMS, SOURCES))
    assert all(set(g) == {"0", "1", "2"} for g in groups.values())
    centers = {}
    for idx, g in groups.items():
        if all(r["status"] == "OK" for r in g.values()):
            centers[idx] = {f: median(float(r[f] or 0) for r in g.values()) for f in prior.METRICS}
    summary = []
    for ds, engine, t in product((*DATASETS, "all"), (*ENGINES, "all"), TEAMS):
        eligible = [(k, a) for k in loc for a in ENGINES if ds in (k[0], "all") and engine in (a, "all")]
        pairs = [(centers[k, a, t, "ref"], centers[k, a, t, "work"]) for k, a in eligible
                 if all((k, a, s, v) in centers for s, v in product(TEAMS, SOURCES))]
        summary.append(dict(ds=ds, algorithm=engine, threads=t, total=len(eligible), **compare(pairs)))
        if engine == "all":
            print(ds, t, len(pairs), summary[-1]["ms_ratio"], summary[-1]["search_ratio"])
    write(dest / "repeat.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--root", type=Path)
    args = parser.parse_args()
    if args.data:
        measure(args.data, args.root, args.dest)
    report(args.dest)
