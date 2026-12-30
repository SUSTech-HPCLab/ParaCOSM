"""Independent repetitions of previous regressions and the largest observed paired losses."""

import argparse
import concurrent.futures
import json
from pathlib import Path
import statistics
from types import SimpleNamespace

from results import ENGINES, FIELDS, STUDY, active, catalog, key, read, write, ratio
import matrix


def cases(trials):
    picked = {}
    for r in read(STUDY / "regressions.csv"):
        picked[key(r), r["algorithm"]] = "previous"
    pairs = {}
    for r in trials:
        k = key(r)
        if r["valid"] == "ok" and active[k] and r["status"] == "OK":
            pairs.setdefault((k, r["algorithm"]), {})[r["layout"], r["threads"]] = float(r["ms"])
    for ds in ("AZ", "LJ", "LS", "OK"):
        for engine in ENGINES:
            subset = {item: t for item, t in pairs.items() if item[0][0] == ds and item[1] == engine}
            for source, reason in [(("auto", "16"), "scaling"), (("byte", "32"), "version")]:
                deltas = [
                    (t["auto", "32"] - t[source], item)
                    for item, t in subset.items()
                    if ("auto", "32") in t and source in t
                ]
                if deltas:
                    loss, item = max(deltas)
                    if loss > 0:
                        picked[item] = picked[item] + "+" + reason if item in picked else reason
    # Append all remaining negative scaling results without changing
    # the ordering (and hence the lane) of the original selection.
    picked = dict(sorted(picked.items()))
    for item, times in sorted(pairs.items()):
        if (
            ("auto", "16") in times
            and ("auto", "32") in times
            and times["auto", "32"] > times["auto", "16"]
        ):
            picked.setdefault(item, "scaling")
    return picked


def run(args, picked):
    versions, layouts = {}, {}
    for variant, exe, layout in [
        ("before", args.before, "byte"),
        ("byte", args.after, "byte"),
        ("bits", args.after, "bits"),
        ("auto", args.after, "auto"),
    ]:
        folder = args.runs / variant
        layouts[folder] = layout
        folder.mkdir(parents=True, exist_ok=True)
        versions[variant] = folder, exe, matrix.digest(exe)
    matrix.opts = SimpleNamespace(
        data=args.data, resident=False, mode="safe_parallel", limit=0, seconds=6, layouts=layouts
    )

    def lane(i):
        for j, (k, a) in enumerate(list(picked)[i::4]):
            # GraphFlow has no optional columns. Compare just the two releases.
            modes = ["before", "auto"] if a == "gf" else list(versions)
            for rep in range(3):
                for t in (16, 32)[:: (-1) ** ((i + j + rep) % 2)]:
                    start = (i + j + rep + int(t == 32)) % len(modes)
                    for v in modes[start:] + modes[:start]:
                        matrix.run(2 * i, catalog[k], a, t, rep, {}, versions[v])

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    raw = []
    for file in sorted(args.runs.glob("*/*.json")):
        r = json.loads(file.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"]
        raw.append(dict(r, variant=file.parent.name))
    write(args.out / "repeats.csv", raw, ["variant"] + FIELDS)


def summarize(folder, trials, picked):
    reference = {(key(r), r["algorithm"]): r for r in trials if r["status"] == "OK"}
    records = read(folder / "repeats.csv")
    groups = {}
    for r in records:
        item = key(r), r["algorithm"]
        assert item in picked and r["status"] in ("OK", "TIMEOUT")
        assert r["layout"] == ("byte" if r["variant"] == "before" else r["variant"])
        t, rep = int(r["threads"]), int(r["rep"])
        group = groups.setdefault(item, {})
        spec = r["variant"], t, rep
        assert spec not in group
        group[spec] = r
        if r["status"] == "OK":
            ref = next(x for (k, _), x in reference.items() if k == key(r))
            assert all(
                r[f] == ref[f]
                for f in ("applied", "pos", "neg", "edges", "final", "changed", "at_cap", "wraps")
            ), r
    summary = []
    for (k, a), reason in sorted(picked.items()):
        g = groups[k, a]
        assert len(set(r["node"] for r in g.values())) == 1
        modes = ["before", "auto"] if a == "gf" else ["before", "byte", "bits", "auto"]
        assert len(g) == len(modes) * 6
        for v in modes:
            d = dict(
                ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], algorithm=a, reason=reason, variant=v
            )
            for t in (16, 32):
                items = [g[v, t, i] for i in range(3)]
                good = [r for r in items if r["status"] == "OK"]
                d[f"ok{t}"] = len(good)
                for field in (
                    "ms",
                    "init",
                    "search",
                    "lag_ms",
                    "mean_lag_ms",
                    "splits",
                    "stolen",
                    "write",
                ):
                    d[field + str(t)] = (
                        statistics.median(float(r[field]) for r in good) if len(good) == 3 else ""
                    )
            d["scale"] = ratio(d["ms16"], d["ms32"]) if d["ms16"] and d["ms32"] else ""
            summary.append(d)
    write(folder / "medians.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    for name in ("data", "runs", "before", "after"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    trials = read(args.out / "trials.csv")
    picked = cases(trials)
    if args.runs:
        run(args, picked)
    summarize(args.out, trials, picked)
