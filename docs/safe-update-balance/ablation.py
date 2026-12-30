"""Measure only the optional candidate columns, holding the adaptive search kernel fixed."""

import argparse
from collections import Counter, defaultdict
import concurrent.futures
from itertools import product
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from results import ENGINES, FIELDS, TEAMS, active, catalog, key, read, write, validate
import matrix

OPTIONS = ("auto", "skip", "bits", "byte")
COUNTS = ("applied", "pos", "neg", "edges", "final", "changed", "at_cap", "wraps")


def cases(folder):
    complete = defaultdict(list)
    for r in read(folder / "trials.csv"):
        k = key(r)
        if (
            k[0] == "LS"
            and k[2] < 55
            and r["layout"] == "auto"
            and r["valid"] == "ok"
            and active[k]
            and r["status"] == "OK"
        ):
            complete[k].append(r)
    by_size, picked = Counter(), {}
    for k, rows in sorted(complete.items()):
        if len(rows) == 4:
            assert len({r["strategy"] for r in rows}) == 1
            if by_size[k[1]] < 6 or rows[0]["strategy"] == "bits":
                picked[k] = rows[0]
                by_size[k[1]] += 1
    assert len(by_size) == 5
    return picked


def run(args, picked):
    versions, layouts = {}, {}
    for opt in OPTIONS:
        folder = args.runs / opt
        folder.mkdir(parents=True, exist_ok=True)
        layouts[folder] = opt
        versions[opt] = folder, args.exe, matrix.digest(args.exe)
    matrix.opts = SimpleNamespace(
        data=args.data,
        resident=False,
        mode="safe_parallel",
        limit=0,
        seconds=6,
        layouts=layouts,
        spare=True,
    )

    def lane(i):
        for j, k in enumerate(sorted(picked)[i::2]):
            for rep in range(3):
                shift = i + j + rep
                for a, engine in enumerate(ENGINES[:: (-1) ** (shift % 2)]):
                    for b, t in enumerate(TEAMS[:: (-1) ** ((shift + a) % 2)]):
                        start = (shift + 2 * a + b) % len(OPTIONS)
                        for v in OPTIONS[start:] + OPTIONS[:start]:
                            matrix.run(4 * i, catalog[k], engine, int(t), rep, {}, versions[v])
            print("done", i, k, flush=True)

    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        list(pool.map(lane, range(2)))
    raw = []
    for file in sorted(args.runs.glob("*/*.json")):
        r = json.loads(file.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"] and r["layout"] == file.parent.name
        raw.append(r)
    write(args.out / "ablation.csv", raw, FIELDS)


def summarize(folder, picked):
    rows = read(folder / "ablation.csv")
    assert len({r["binary"] for r in rows}) == 1
    groups = defaultdict(dict)
    for r in rows:
        k = key(r)
        ref = picked[k]
        assert validate(r) in ("OK", "TIMEOUT")
        spec = r["algorithm"], r["threads"], r["layout"], int(r["rep"])
        assert spec not in groups[k]
        groups[k][spec] = r
        if r["status"] == "OK":
            assert all(r[f] == ref[f] for f in COUNTS)
            assert r["strategy"] == (ref["strategy"] if r["layout"] == "auto" else r["layout"])
    records = []
    for i, (k, ref) in enumerate(picked.items()):
        group = groups[k]
        assert len(group) == 48 and {r["node"] for r in group.values()} == {str(4 * (i % 2))}
        for engine, t, opt in product(ENGINES, TEAMS, OPTIONS):
            samples = [group[engine, t, opt, rep] for rep in range(3)]
            good = [r for r in samples if r["status"] == "OK"]
            d = dict(
                ds=k[0],
                size=k[1],
                rank=k[2],
                q=ref["q"],
                algorithm=engine,
                threads=t,
                choice=ref["strategy"],
                layout=opt,
                ok=len(good),
            )
            for field in ("ms", "search", "dcs_ms", "init", "write", "rss_kb"):
                d[field] = median(float(r[field]) for r in good) if len(good) == 3 else ""
            records.append(d)
    write(folder / "ablation-medians.csv", records)
    print(
        len(rows), Counter(r["status"] for r in rows), Counter(r["strategy"] for r in picked.values())
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    for name in ("data", "runs", "exe"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    picked = cases(args.out)
    if args.runs:
        run(args, picked)
    summarize(args.out, picked)
