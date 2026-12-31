"""Interleave paired TF trials on every file using either new reuse mechanism."""
import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from study import analyze, prior, read, write
from sweep import catalog, key, matrix, TEAMS

MODES = ("unshared", "release")
ROUNDS = 3


def cases(dest):
    selected = {}
    for row in read(dest / "plans.csv"):
        if int(row["reused_factors"]) or int(row["triple_cores"]):
            selected[key(row)] = row
    return selected


def run(data, root, dest):
    configs = {}
    for mode in MODES:
        folder = root / ("reuse-" + mode)
        folder.mkdir(exist_ok=True)
        configs[mode] = folder, root / mode, matrix.digest(root / mode)
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, spare=True,
                                  limit=0, seconds=18, layouts={c[0]: "cost" for c in configs.values()})
    for i, k in enumerate(sorted(cases(dest))):
        for rep in range(ROUNDS):
            for j, t in enumerate((16, 32)[::(-1)**(i + rep)]):
                for mode in MODES[::(-1)**(i + j + rep)]:
                    matrix.run(4, catalog[k], "tf", t, rep, {}, configs[mode])
    results = []
    for mode, (path, _, _) in configs.items():
        for p in sorted(path.glob("*.json")):
            results.append(dict(json.loads(p.read_text()), variant=mode))
    write(dest / "ablation-trials.csv", results, prior.FIELDS)


def report(dest):
    chosen = cases(dest)
    # A different team size can change the selected plan. Require the
    # same kernel across modes and repetitions within each team.
    plan = {}
    team_stats = {}
    groups = defaultdict(dict)
    hashes = defaultdict(set)
    for r in read(dest / "ablation-trials.csv"):
        k, v, t = key(r), r["variant"], r["threads"]
        assert r["node"] == "4" and r["layout"] == "cost" and r["algorithm"] == "tf"
        assert catalog[k]["sha256"] == r["sha256"]
        hashes[v].add(r["binary"])
        assert prior.validate(r, seconds=18) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            for field in ("pos", "wraps", "at_cap", "changed"):
                assert r[field] == chosen[k][field], (k, field)
            signature = (r["kernel"], r["terms"], r["triple_cores"])
            assert plan.setdefault((k, t), signature) == signature
            if v == "release":
                team_stats[k, t] = r
        bucket = groups[k, v, t]
        assert r["rep"] not in bucket
        bucket[r["rep"]] = r
    assert all(len(hashes[v]) == 1 for v in MODES)
    assert hashes["release"] != hashes["unshared"]
    assert hashes["release"] == {r["binary"] for r in read(dest / "trials.csv") if r["variant"] == "work"}
    assert set(groups) == set(product(chosen, MODES, TEAMS))
    centers = {}
    for idx, bucket in groups.items():
        assert set(bucket) == {str(i) for i in range(ROUNDS)}
        if all(r["status"] == "OK" for r in bucket.values()):
            centers[idx] = {f: median(float(r[f] or 0) for r in bucket.values())
                            for f in prior.METRICS + ["fill_bytes", "rss_kb", "block_ms"]}
    summary = []
    common = [k for k in sorted(chosen) if all((k, v, t) in centers for v, t in product(MODES, TEAMS))]
    for k, t in product(common, TEAMS):
        a, b = (centers[k, v, t] for v in MODES)
        item = dict(ds=k[0], size=k[1], rank=k[2], q=chosen[k]["q"], threads=t)
        for field in ("reused_factors", "triple_cores"):
            item[field] = team_stats[k, t][field]
        for field in ("ms", "search", "init", "block_ms", "fill_bytes", "rss_kb"):
            item[field + "_unshared"] = a[field]
            item[field + "_release"] = b[field]
        item["speedup"] = prior.ratio(a["ms"], b["ms"])
        summary.append(item)
    write(dest / "ablation.csv", summary)
    for t in TEAMS:
        pairs = [(centers[k, "unshared", t], centers[k, "release", t]) for k in common]
        stats = analyze.compare(pairs)
        print("reuse", t, len(common), "of", len(chosen), stats["ms_ratio"], stats["search_ratio"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--root", type=Path)
    args = parser.parse_args()
    if args.data:
        run(args.data, args.root, args.dest)
    report(args.dest)
