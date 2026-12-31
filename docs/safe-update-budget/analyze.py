"""Export the new measurements, verify all configurations and pair identical streams."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from statistics import median
from math import fsum
import sys

HERE = Path(__file__).resolve().parent
RINGS = HERE.parent / "safe-update-rings"
sys.path.insert(0, str(RINGS))
import summarize as prior
from sweep import ENGINES, TEAMS, active, catalog, key, read
from report import validate, write

EXTRA = "sha256 trained paired_samples merged_terms rerooted lifted label_pairs projected_visits".split()
DATASETS = ("AZ", "LJ", "LS", "OK")
SOURCES = ("ref", "work")
ENGINES_ALL = (*ENGINES, "all")


def audit(rows, partial):
    for r in rows:
        k = key(r)
        assert r["sha256"] == catalog[k]["sha256"], k
        assert r["variant"] in SOURCES and r["algorithm"] in prior.VARIANTS[r["variant"]]
    data = prior.audit(rows, partial=partial)
    history = [r for r in read(RINGS / "trials.csv") if r["variant"] == "work"]
    archived = {(key(r), r["algorithm"], r["threads"]): r for r in history}
    assert len(archived) == len(history) == len(active) * len(ENGINES) * len(TEAMS)
    before = {r["binary"] for r in history}
    assert len(before) == 1
    assert all((r["binary"] in before) == (r["variant"] == "ref") for r in rows)
    complete = {}
    new_answers = set()
    for k, g in sorted(data.items()):
        expected = set()
        for a, t in product(ENGINES, TEAMS):
            old = archived[k, a, t]
            assert validate(old) in ("OK", "TIMEOUT")
            assert old["node"] == prior.LOCATIONS[k] and old["layout"] == "cost"
            if old["status"] == "OK":
                expected.add(prior.signature(old))
            if a in ENGINES[2:]:
                g["ref", a, t] = old
        answers = {prior.signature(r) for r in g.values() if r["status"] == "OK"}
        assert len(answers | expected) <= 1, (k, answers, expected)
        if answers and not expected:
            new_answers.add(k)
        if len(g) == 2 * len(ENGINES) * len(TEAMS):
            complete[k] = g
    assert partial or set(complete) == set(active)
    print("complete files", len(complete), "without archived answer", len(new_answers))
    return complete


def compare(pairs):
    d = prior.compare(pairs)
    # Use compensated sums across Python versions. The default
    # float summation changed between the collection and report hosts.
    for metric in prior.METRICS:
        a, b = (fsum(float(pair[i][metric] or 0) for pair in pairs) for i in range(2))
        d[metric + "_a"] = round(a, 5)
        d[metric + "_b"] = round(b, 5)
        d[metric + "_ratio"] = prior.ratio(a, b)
    for metric in ("init", "write", "wall"):
        ratios = [float(x[metric])/float(y[metric]) for x, y in pairs if float(y[metric])]
        d[metric + "_median"] = round(median(ratios), 6) if ratios else ""
    d["search_wins"] = sum(float(x["search"]) > float(y["search"]) for x, y in pairs)
    return d


def ok(g, *configs):
    return all(g[c]["status"] == "OK" for c in configs)


def summarize(data, dest):
    coverage, matched, scaling, changes, limits, kernels = [], [], [], [], [], []
    for ds, size, engine in product((*DATASETS, "all"), (*range(6, 11), "all"), ENGINES_ALL):
        subset = [(g, a) for k, g in data.items() if ds in (k[0], "all") and size in (k[1], "all")
                  for a in ENGINES if engine in (a, "all")]
        label = dict(ds=ds, size=size, algorithm=engine, total=len(subset))
        common = [(g, a) for g, a in subset if ok(g, *product(SOURCES, [a], TEAMS))]
        for v in SOURCES:
            both = [(g, a) for g, a in subset if ok(g, (v, a, "16"), (v, a, "32"))]
            for name, cohort in (("within", both), ("common", common)):
                pairs = [(g[v, a, "16"], g[v, a, "32"]) for g, a in cohort]
                scaling.append(dict(**label, variant=v, cohort=name, **compare(pairs)))
            for t in TEAMS:
                done = [g[v, a, t] for g, a in subset if ok(g, (v, a, t))]
                coverage.append(dict(**label, variant=v, threads=t, ok=len(done),
                                     timeout=len(subset)-len(done),
                                     wrapped=sum(int(r["wraps"]) > 0 for r in done),
                                     capped=sum(int(r["at_cap"]) > 0 for r in done)))
        for t in TEAMS:
            won = lost = 0
            for g, a in subset:
                old = ok(g, ("ref", a, t))
                new = ok(g, ("work", a, t))
                won += new and not old
                lost += old and not new
            pairs = [(g["ref", a, t], g["work", a, t]) for g, a in common]
            matched.append(dict(**label, threads=t, recovered=won, lost=lost, **compare(pairs)))
    hist = Counter()
    for k, group in sorted(data.items()):
        meta = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"])
        for a, t in product(ENGINES, TEAMS):
            old, new = (group[v, a, t] for v in SOURCES)
            if old["status"] != new["status"]:
                changes.append(dict(**meta, algorithm=a, threads=t, before=old["status"],
                                    after=new["status"], kernel=new["kernel"] or old["kernel"]))
            for v, r in zip(SOURCES, (old, new)):
                hist[k[0], k[1], a, t, v, r["kernel"] or r["status"]] += 1
                if r["status"] == "OK" and (int(r["at_cap"]) or int(r["wraps"])):
                    limits.append(dict(**meta, algorithm=a, threads=t, variant=v,
                                       pos=r["pos"], wraps=r["wraps"], at_cap=r["at_cap"],
                                       with_carries=int(r["pos"])+(int(r["wraps"]) << 64)))
    for (ds, size, a, t, v, kernel), count in sorted(hist.items()):
        kernels.append(dict(ds=ds, size=size, algorithm=a, threads=t,
                            variant=v, kernel=kernel, n=count))
    for name, table in (("coverage", coverage), ("matched", matched), ("scaling", scaling),
                        ("transitions", changes), ("limits", limits), ("kernels", kernels)):
        if table:
            write(dest / (name + ".csv"), table)
    for r in matched:
        if r["algorithm"] == "all" and r["size"] == "all":
            print(r["ds"], r["threads"], r["paired"], r["recovered"], r["lost"],
                  r["ms_ratio"], r["search_ratio"], r["ms_median"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.raw:
        prior.FIELDS = list(dict.fromkeys(prior.FIELDS + EXTRA))
        prior.export(args.raw, args.out / "trials.csv", False)
    data = audit(read(args.out / "trials.csv"), args.partial)
    if data:
        summarize(data, args.out)
