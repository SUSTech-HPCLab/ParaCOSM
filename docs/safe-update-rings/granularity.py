"""Diagnostic only. Limit the nominal number of quotient slices, keep 32 workers."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from sweep import catalog, key, matrix, read
from summarize import FIELDS, ratio, signature, validate, write


def select(study):
    groups = defaultdict(dict)
    for r in study:
        if (r["variant"] == "work" and r["status"] == "OK" and r["algorithm"] == "tf"
                and r["kernel"] in ("quotient", "cyclic_quotient")):
            groups[key(r)][r["threads"]] = r
    return {k: g["32"] for k, g in sorted(groups.items()) if len(g) == 2 and
            g["16"]["kernel"] == g["32"]["kernel"] and int(g["32"]["slices"]) > 1}


def run(data, exe, coarse, groups, raw, path):
    folders = {raw / v: "cost" for v in ("work", "coarse")}
    for folder in folders:
        folder.mkdir(parents=True, exist_ok=True)
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                  seconds=6, layouts=folders)
    configs = [(d, e, matrix.digest(e)) for d, e in zip(folders, (exe, coarse))]

    def lane(i):
        for j, k in enumerate(list(groups)[i::4]):
            for rep in range(3):
                for config in configs[::(-1)**(i + j + rep)]:
                    matrix.run(2 * i, catalog[k], "tf", 32, rep, {}, config)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    rows = []
    for f in sorted(raw.glob("*/*.json")):
        r = json.loads(f.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"]
        rows.append(dict(r, variant=f.parent.name))
    write(path, rows, FIELDS)


def summarize(dest, groups, rows):
    hashes = defaultdict(set)
    expected = {(k, v, str(i)) for k in groups for v in ("work", "coarse") for i in range(3)}
    times = defaultdict(list)
    for r in rows:
        k, v = key(r), r["variant"]
        expected.remove((k, v, r["rep"]))
        assert r["algorithm"] == "tf" and r["threads"] == "32" and r["layout"] == "cost"
        assert int(r["node"]) == 2 * (list(groups).index(k) % 4)
        hashes[v].add(r["binary"])
        assert validate(r) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert signature(r) == signature(groups[k]) and r["kernel"] == groups[k]["kernel"]
            times[k, v].append(r)
    assert not expected and len(hashes["coarse"]) == 1 and hashes["work"].isdisjoint(hashes["coarse"])
    assert hashes["work"] == {r["binary"] for r in groups.values()}
    output = []
    for k, r in groups.items():
        row = dict(ds=k[0], size=k[1], rank=k[2], q=r["q"], kernel=r["kernel"])
        for v in ("work", "coarse"):
            g = times[k, v]
            row[v + "_ok"] = len(g)
            row[v + "_slices"] = g[0]["slices"] if g else ""
            for f in ("ms", "search"):
                row[v + "_" + f] = median(float(x[f]) for x in g) if len(g) == 3 else ""
        for f in ("ms", "search"):
            a, b = row["work_" + f], row["coarse_" + f]
            row[f + "_ratio"] = ratio(a, b) if a and b else ""
        output.append(row)
    write(dest / "granularity.csv", output)
    print("files", len(groups), "trials", len(rows), "complete", sum(bool(r["ms_ratio"]) for r in output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--run", nargs=3, type=Path, metavar=("DATA", "WORK", "COARSE"))
    args = parser.parse_args()
    groups = select(read(args.dest / "trials.csv"))
    path = args.dest / "granularity-trials.csv"
    if args.run:
        run(*args.run, groups, args.raw, path)
    summarize(args.dest, groups, read(path))
