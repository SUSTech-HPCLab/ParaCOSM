"""Validate and summarize the paired Safe Update experiment with the standard library."""

import argparse
from collections import Counter, defaultdict
import itertools
import json
from pathlib import Path
import statistics
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "safe-update-index"
sys.path.insert(0, str(STUDY))
import report  # noqa: E402
from report import key, read, write, validate, answer, MANIFEST  # noqa: E402

FIELDS = (
    report.COLUMNS
    + """kind layout columns strategy aux_ms hot_keys weighted tiny_roles
factored arms priority grain lag_ms mean_lag_ms min_jobs max_jobs head_loads advances
shared relayed nested_candidates max_level remote_candidates remote_loads writers
wraps at_cap""".split()
)
ENGINES = ("tf", "sb")
LAYOUTS = ("byte", "auto")
TEAMS = ("16", "32")
CONFIGS = tuple(itertools.product(ENGINES, LAYOUTS, TEAMS))
catalog = report.catalog = {key(r): r for r in read(MANIFEST / "catalog.csv")}
active = report.active = {
    key(r): int(r["expected_applied"]) for r in read(MANIFEST / "eligibility.csv")
}
report.audit = {r["ds"]: (int(r["base"]), int(r["updates"])) for r in read(MANIFEST / "audit.csv")}
eligible = {k for k, r in catalog.items() if r["valid"] in ("ok", "non_simple")}


def export(root, dest):
    trials = []
    for layout in LAYOUTS:
        for file in (root / layout).glob("*.json"):
            r = json.loads(file.read_text())
            assert r["layout"] == layout and r["sha256"] == catalog[key(r)]["sha256"]
            if "error" in r:
                r["error"] = r["error"].rstrip()
            trials.append(r)
    trials.sort(key=lambda r: (key(r), r["algorithm"], r["layout"], r["threads"]))
    write(dest / "trials.csv", trials, FIELDS)


def audit(trials, partial=False):
    prior = {}
    for r in read(STUDY / "main.csv"):
        if r["status"] == "OK":
            prior.setdefault(key(r), set()).add(answer(r))
    groups = defaultdict(dict)
    binaries = defaultdict(set)
    answers = defaultdict(set)
    for r in trials:
        k = key(r)
        c = r["algorithm"], r["layout"], r["threads"]
        assert k in eligible and c in CONFIGS and c not in groups[k], (k, c)
        assert r["rep"] == "0" and r["node"] in ("0", "2", "4", "6")
        assert r["split"] == catalog[k]["split"] and r["kind"] == catalog[k]["kind"]
        assert validate(r) in ("OK", "TIMEOUT"), (k, c, r)
        groups[k][c] = r
        binaries[r["layout"]].add(r["binary"])
        if r["status"] != "OK":
            continue
        assert float(r["ms"]) > 0 and float(r["prep"]) >= 0
        if active[k]:
            assert r["columns"] == r["layout"] and r["shape"] == ("tree" if c[0] == "tf" else "dag")
            assert r["wraps"] and r["at_cap"] and int(r["active"]) > 0
            assert float(r["lag_ms"]) >= 0 and float(r["mean_lag_ms"]) >= 0
            if r["layout"] == "auto":
                assert r["strategy"] in ("skip", "bits")
        answers[k].add(answer(r) + (int(r["wraps"] or 0), int(r["at_cap"] or 0)))
        if k in prior:
            assert prior[k] == {answer(r)}, (k, c, prior[k], answer(r))
    if not partial:
        assert len(groups) == len(eligible) == 1951
        assert len(trials) == 15608
        assert all(len(v) == 1 for v in binaries.values()) and binaries["byte"] != binaries["auto"]
    for k, group in groups.items():
        assert len({r["node"] for r in group.values()}) == 1
        assert len(answers[k]) <= 1, (k, answers[k])
        if not partial:
            assert len(group) == len(CONFIGS)
    print(
        "rows",
        len(trials),
        Counter(r["status"] for r in trials),
        "full groups",
        sum(len(g) == len(CONFIGS) for g in groups.values()),
    )
    print(
        "files with answers",
        sum(bool(s) for s in answers.values()),
        "also in previous release",
        sum(bool(s) and k in prior for k, s in answers.items()),
    )
    return groups


def ok(row):
    return row["status"] == "OK"


def ratio(a, b):
    return round(a / b, 6) if b else ""


def coverage(groups, dest):
    records, transitions, overflows = [], [], []
    for k in sorted(groups):
        ds, size, rank = k
        r = catalog[k]
        info = dict(
            ds=ds,
            size=size,
            rank=rank,
            q=r["q"],
            valid=r["valid"],
            split=r["split"],
            relevant=active[k],
            kind=r["kind"],
        )
        g = groups[k]
        all_ok = [v for v in g.values() if ok(v)]
        if all_ok:
            x = all_ok[0]
            if int(x["wraps"] or 0) or int(x["at_cap"] or 0):
                overflows.append(
                    dict(
                        info,
                        pos=x["pos"],
                        wraps=x["wraps"],
                        at_cap=x["at_cap"],
                        total_with_carries=int(x["pos"]) + (int(x["wraps"]) << 64),
                    )
                )
        for a in ENGINES:
            for t in TEAMS:
                old, new = (g[a, v, t] for v in LAYOUTS)
                if ok(old) != ok(new):
                    transitions.append(
                        dict(
                            info,
                            algorithm=a,
                            threads=t,
                            byte=old["status"],
                            auto=new["status"],
                            byte_ms=old["ms"],
                            auto_ms=new["ms"],
                        )
                    )
            x, y, u, v = [g[a, layout, t] for layout in LAYOUTS for t in TEAMS]
            if not (ok(u) and ok(v)):
                continue
            records.append(
                dict(
                    info,
                    algorithm=a,
                    node=v["node"],
                    byte16=x["ms"],
                    byte32=y["ms"],
                    auto16=u["ms"],
                    auto32=v["ms"],
                    strategy=v["strategy"],
                    scale=ratio(float(u["ms"]), float(v["ms"])),
                    change32=ratio(float(y["ms"]), float(v["ms"])) if ok(y) else "",
                    search16=u["search"],
                    search32=v["search"],
                    lag16=u["lag_ms"],
                    lag32=v["lag_ms"],
                )
            )
    write(dest / "pairs.csv", records)
    columns = "ds size rank q valid split relevant kind ".split()
    write(
        dest / "transitions.csv",
        transitions,
        columns + "algorithm threads byte auto byte_ms auto_ms".split(),
    )
    write(dest / "counter.csv", overflows, columns + "pos wraps at_cap total_with_carries".split())


def summarize(groups, dest):
    summary, stage, scaling = [], [], []

    def scope(k):
        if catalog[k]["valid"] == "non_simple":
            return ["normalized"]
        if not active[k]:
            return ["inactive"]
        return ["active", "evaluation"] if k[2] >= 10 else ["active", "pilot"]

    cells = defaultdict(list)
    for k, g in sorted(groups.items()):
        for label in scope(k):
            for d, s in [(k[0], k[1]), (k[0], 0), ("all", 0)]:
                cells[label, d, s].append(g)

    def ms(r):
        return float(r["ms"])

    for (label, d, s), cell in sorted(cells.items()):
        for a in ENGINES:
            meta = dict(scope=label, ds=d, size=s, algorithm=a, n=len(cell))
            common = [g for g in cell if all(ok(g[a, layout, t]) for layout in LAYOUTS for t in TEAMS)]
            row = dict(meta, paired4=len(common))
            for layout in LAYOUTS:
                pairs = [
                    (g[a, layout, "16"], g[a, layout, "32"])
                    for g in cell
                    if all(ok(g[a, layout, t]) for t in TEAMS)
                ]
                speeds = [ms(x) / ms(y) for x, y in pairs]
                scaling.append(
                    dict(
                        meta,
                        layout=layout,
                        paired=len(pairs),
                        faster=sum(v > 1 for v in speeds),
                        speed=ratio(sum(ms(x) for x, _ in pairs), sum(ms(y) for _, y in pairs)),
                        median=round(statistics.median(speeds), 6) if speeds else "",
                        geomean=round(statistics.geometric_mean(speeds), 6) if speeds else "",
                    )
                )
                for t in TEAMS:
                    rs = [g[a, layout, t] for g in common]
                    row[layout + t + "_ok"] = sum(ok(g[a, layout, t]) for g in cell)
                    row[layout + t] = round(sum(map(ms, rs)), 6)
                    part = dict(meta, paired4=len(rs), layout=layout, threads=t)
                    for field in (
                        "prep",
                        "ms",
                        "init",
                        "dcs_ms",
                        "aux_ms",
                        "search",
                        "write",
                        "span_ms",
                        "pipeline",
                        "tail",
                        "lag_ms",
                        "mean_lag_ms",
                        "splits",
                        "stolen",
                        "advances",
                        "rss_kb",
                        "wall",
                    ):
                        values = [float(r[field]) for r in rs if r[field]]
                        part[field] = (
                            round(statistics.mean(values), 6) if len(values) == len(rs) and rs else ""
                        )
                    stage.append(part)
                row[layout + "_scale"] = ratio(row[layout + "16"], row[layout + "32"])
            for t in TEAMS:
                x, y = "byte" + t, "auto" + t
                row["speed" + t] = ratio(row[x], row[y])
                row["faster" + t] = sum(ms(g[a, "byte", t]) > ms(g[a, "auto", t]) for g in common)
                row["gained" + t] = sum(ok(g[a, "auto", t]) and not ok(g[a, "byte", t]) for g in cell)
                row["lost" + t] = sum(ok(g[a, "byte", t]) and not ok(g[a, "auto", t]) for g in cell)
            summary.append(row)
    write(dest / "summary.csv", summary)
    write(dest / "stages.csv", stage)
    write(dest / "scaling.csv", scaling)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?", default=HERE)
    parser.add_argument("--export", type=Path)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    if args.export:
        export(args.export, args.folder)
    groups = audit(read(args.folder / "trials.csv"), args.partial)
    full = {k: g for k, g in groups.items() if len(g) == len(CONFIGS)}
    if full:
        coverage(full, args.folder)
        summarize(full, args.folder)
