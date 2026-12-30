"""Audit all trial keys, graph counts and matches before comparing elapsed times."""

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
from statistics import median
import sys

from sweep import HERE, PREVIOUS, ENGINES, TEAMS, active, catalog, key, lanes, read
from profiles import controls

sys.path.insert(0, str(PREVIOUS.parent / "safe-update-balance"))
from results import FIELDS, validate, write
from report import answer

SHAPES = dict(tf="tree", sb="dag", ns="cover", cg="local")
FIELDS = ["variant"] + FIELDS + """visits peak build avoid handoff dense joins bindings terms cycles
cached_endpoints slices folded open_paths sparse_cores reused_cores alternate fallbacks""".split()
VARIANTS = {"ref": ENGINES[:2], "work": ENGINES}
CONFIGS = [(v, a, t) for v, engines in VARIANTS.items() for a in engines for t in TEAMS]
METRICS = "ms init search write span_ms tail dcs_ms lag_ms wall".split()
LOCATIONS = {k: str(2 * i) for i, queue in enumerate(lanes()) for k in queue}


def export(root, dest, control):
    trials = []
    for name in (("byte", "cost") if control else VARIANTS):
        for path in (root / name).glob("*.json"):
            r = json.loads(path.read_text())
            assert r["sha256"] == catalog[key(r)]["sha256"], path
            trials.append(dict(r, variant=name))
    trials.sort(key=lambda r: (key(r), r["algorithm"], r["variant"], r["threads"], r["rep"]))
    write(dest, trials, FIELDS)


def signature(r):
    return answer(r) + (int(r["wraps"] or 0), int(r["at_cap"] or 0))


def audit(rows, partial=False, control=False):
    independent = defaultdict(set)
    for r in read(PREVIOUS / "trials.csv"):
        if r["status"] == "OK" and key(r) in active:
            independent[key(r)].add(signature(r))
    results = defaultdict(dict)
    hashes = defaultdict(set)
    answers = defaultdict(set)
    for r in rows:
        k, v, a, t = key(r), r["variant"], r["algorithm"], r["threads"]
        assert k in active and a in SHAPES and t in TEAMS and k[1] in range(6, 11)
        assert r["kind"] == catalog[k]["kind"] and r["split"] == catalog[k]["split"]
        if control:
            assert v == r["layout"] and v in ("byte", "cost")
            index = (v, a, t, r["rep"])
        else:
            assert r["layout"] == "cost" and r["rep"] == "0" and r["node"] == LOCATIONS[k]
            index = (v, a, t)
        assert index not in results[k], (k, index)
        results[k][index] = r
        hashes[v].add(r["binary"])
        assert validate(r) in ("TIMEOUT", "OK"), (r, validate(r))
        if r["status"] == "OK":
            assert float(r["ms"]) > 0 and r["shape"] == SHAPES[a] and r["columns"] == r["layout"]
            assert r["strategy"] in (("byte",) if r["layout"] == "byte" else ("skip", "bits"))
            assert 0 < int(r["active"]) <= int(t) and int(r["changed"]) <= active[k]
            assert r["wraps"] and r["at_cap"] and float(r["search"]) >= 0
            answers[k].add(signature(r))
    assert all(len(v) == 1 for v in hashes.values()), hashes
    for k, seen in answers.items():
        assert len(seen | independent[k]) == 1, (k, seen, independent[k])
    if not partial:
        if control:
            expected = set(product(("byte", "cost"), ENGINES[2:], TEAMS, ("0", "1", "2")))
            assert set(results) == set(controls()) and hashes["byte"] == hashes["cost"]
        else:
            expected = set(CONFIGS)
            assert len(active) == 1591 and set(results) == set(active)
            assert hashes["work"] != hashes["ref"]
        assert all(set(g) == expected for g in results.values())
    print("trials", len(rows), "files", len(results), "answered", len(answers),
          "with earlier count", sum(bool(independent[k]) for k in answers))
    print("status", Counter((r["variant"], r["status"]) for r in rows))
    return results


def ratio(x, y):
    return round(x / y, 6) if y else ""


def compare(pairs):
    summary = dict(paired=len(pairs),
                   faster=sum(float(x["ms"]) > float(y["ms"]) for x, y in pairs))
    for metric in METRICS:
        a = [float(x[metric] or 0) for x, _ in pairs]
        b = [float(y[metric] or 0) for _, y in pairs]
        summary[metric + "_a"] = round(sum(a), 5)
        summary[metric + "_b"] = round(sum(b), 5)
        summary[metric + "_ratio"] = ratio(sum(a), sum(b))
        if metric in ("ms", "search"):
            ratios = [x / y for x, y in zip(a, b) if y]
            summary[metric + "_median"] = round(median(ratios), 6) if ratios else ""
    return summary


def ok(group, *keys):
    return all(group[k]["status"] == "OK" for k in keys)


def summary(results, dest):
    coverage, scaling, matched, transition, overflow = [], [], [], [], []
    for ds in ("AZ", "LJ", "LS", "OK", "all"):
        for size in (*range(6, 11), "all"):
            for split in ("all", "test"):
                subset = [g for k, g in results.items() if (ds == k[0] or ds == "all")
                          and (size == k[1] or size == "all") and (split == "all" or catalog[k]["split"] == split)]
                label = dict(ds=ds, size=size, split=split, total=len(subset))
                for v, a, t in CONFIGS:
                    done = [g[v, a, t] for g in subset if ok(g, (v, a, t))]
                    coverage.append(dict(**label, variant=v, algorithm=a, threads=t, ok=len(done),
                                         timeouts=len(subset) - len(done),
                                         at_cap=sum(int(r["at_cap"]) > 0 for r in done),
                                         wrapped=sum(int(r["wraps"]) > 0 for r in done)))
                for v, engines in VARIANTS.items():
                    for a in engines:
                        lo, hi = [(v, a, t) for t in TEAMS]
                        pairs = [(g[lo], g[hi]) for g in subset if ok(g, lo, hi)]
                        scaling.append(dict(**label, variant=v, algorithm=a, **compare(pairs)))
                for a in ENGINES[:2]:
                    both = [g for g in subset if ok(g, *product(VARIANTS, [a], TEAMS))]
                    for t in TEAMS:
                        lo, hi = ("ref", a, t), ("work", a, t)
                        won = sum(not ok(g, lo) and ok(g, hi) for g in subset)
                        lost = sum(ok(g, lo) and not ok(g, hi) for g in subset)
                        matched.append(dict(**label, algorithm=a, threads=t, recovered=won, lost=lost,
                                            **compare([(g[lo], g[hi]) for g in both])))
    for k, g in sorted(results.items()):
        meta = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], split=catalog[k]["split"])
        for v, a, t in CONFIGS:
            row = g[v, a, t]
            if row["status"] == "OK" and (int(row["wraps"]) or int(row["at_cap"])):
                overflow.append(dict(**meta, variant=v, algorithm=a, threads=t, pos=row["pos"],
                                     wraps=row["wraps"], at_cap=row["at_cap"],
                                     with_carries=int(row["pos"]) + (int(row["wraps"]) << 64)))
        for a in ENGINES[:2]:
            for t in TEAMS:
                before, after = [g[v, a, t] for v in VARIANTS]
                if before["status"] != after["status"]:
                    transition.append(dict(**meta, algorithm=a, threads=t, before=before["status"],
                                           after=after["status"], kernel=after["kernel"] or before["kernel"]))
    for file, rows in (("coverage", coverage), ("scaling", scaling), ("matched", matched),
                       ("timeouts", transition), ("limits", overflow)):
        write(dest / (file + ".csv"), rows)


def ablation(rows, dest):
    results = audit(rows, control=True)
    study = read(dest / "trials.csv")
    prior = {key(r): signature(r) for r in study if r["status"] == "OK"}
    assert {r["binary"] for r in rows} == {r["binary"] for r in study if r["variant"] == "work"}
    for r in rows:
        if r["status"] == "OK" and key(r) in prior:
            assert signature(r) == prior[key(r)]
    summary = []
    for k, g in sorted(results.items()):
        for a, t in product(ENGINES[2:], TEAMS):
            rec = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], algorithm=a, threads=t)
            for v in ("byte", "cost"):
                times = [float(g[v, a, t, rep]["ms"]) for rep in ("0", "1", "2") if ok(g, (v, a, t, rep))]
                rec[v + "_ok"] = len(times)
                rec[v + "_ms"] = median(times) if len(times) == 3 else ""
            rec["ratio"] = (ratio(rec["byte_ms"], rec["cost_ms"])
                            if rec["byte_ms"] and rec["cost_ms"] else "")
            summary.append(rec)
    write(dest / "controls.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--control", action="store_true")
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True, parents=True)
    path = args.dest / ("profile-trials.csv" if args.control else "trials.csv")
    if args.raw:
        export(args.raw, path, args.control)
    rows = read(path)
    if args.control:
        ablation(rows, args.dest)
    else:
        results = audit(rows, partial=args.partial)
        if not args.partial:
            summary(results, args.dest)
