"""Export actual trials, audit completion and report matched elapsed times."""

import argparse
import csv
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANIFEST = HERE.parent / "safe-update-cross"
ALGOS = ("tf", "sb", "gf")
TEAMS = (16, 32)
COLUMNS = """ds size rank q valid split algorithm threads node rep mode binary limit cap resident
status wall input prep ms init dcs_ms search write span_ms pipeline tail shape active jobs
edges applied changed pos neg final rss_kb kernel splits stolen nested remote_borrows error""".split()


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows, fields=None):
    if not rows and fields is None:
        raise ValueError(f"no records for {path}")
    with path.open("w", newline="") as f:
        w = csv.DictWriter(
            f, fields or list(rows[0]), lineterminator="\n", extrasaction="ignore"
        )
        w.writeheader()
        w.writerows(rows)


def key(row):
    return row["ds"], int(row["size"]), int(row["rank"])


def export(folder, dest):
    rows = []
    for file in folder.glob("*.json"):
        r = json.loads(file.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"]
        if "error" in r:
            r["error"] = r["error"].rstrip()
        rows.append(r)
    if not rows or len({r["binary"] for r in rows}) != 1:
        raise ValueError(f"missing trials or mixed binaries in {folder}")
    rows.sort(key=lambda r: (key(r), r["algorithm"], r["threads"], r["rep"]))
    write(dest, rows, COLUMNS)


def answer(r):
    return tuple(int(r[k]) for k in ("changed", "pos", "neg"))


def validate(r, native=False, seconds=6):
    k = key(r)
    info = catalog[k]
    assert r["q"] == info["q"] and r["valid"] == info["valid"]
    assert r["resident"] == "False" and r["limit"] == "0" and r["cap"] == str(seconds)
    assert r["mode"] == ("batch3" if native else "safe_parallel")
    if r["status"] != "OK":
        return r["status"]
    base, updates = audit[r["ds"]]
    passed = (
        int(r["input"]) == int(r["edges"]) == updates
        and int(r["neg"]) == 0
        and int(r["final"]) == base + active[k]
        and (native or int(r["applied"]) == active[k] == int(r["jobs"]))
    )
    return "OK" if passed else "MISMATCH"


def ratios(pairs):
    """Pairs always give the numerator and denominator on identical inputs."""

    def ratio(column):
        def value(r):
            if column == "inclusive":
                return float(r["prep"]) + float(r["ms"])
            return float(r[column] or 0)

        if column == "search" and any(not r[column] for pair in pairs for r in pair):
            return ""
        a = sum(value(x) for x, _ in pairs)
        b = sum(value(y) for _, y in pairs)
        return round(a / b, 5) if b else ""

    return dict(
        n=len(pairs),
        faster=sum(float(x["ms"]) > float(y["ms"]) for x, y in pairs),
        speed=ratio("ms"),
        inclusive=ratio("inclusive"),
        search=ratio("search"),
    )


def summarize(trials, dest):
    table = defaultdict(dict)
    for r in trials:
        k = key(r)
        slot = r["algorithm"], int(r["threads"])
        assert slot not in table[k] and r["rep"] == "0"
        r["assessment"] = validate(r)
        table[k][slot] = r
    assert len(table) == 1951 and len(trials) == 11706
    for k, group in table.items():
        assert set(group) == set(product(ALGOS, TEAMS))
        assert len({r["node"] for r in group.values()}) == 1
        ok = [r for r in group.values() if r["assessment"] == "OK"]
        if len({answer(r) for r in ok}) > 1:
            for r in ok:
                r["assessment"] = "MISMATCH"
        elif len(ok) == 1:
            ok[0]["assessment"] = "UNVERIFIED"
    write(dest / "assessed.csv", trials, COLUMNS + ["assessment"])
    print("Main", Counter(r["assessment"] for r in trials))
    results, comparisons, regressions, stages = [], [], [], []
    for scope, ds, size in product(
        ("simple", "active", "evaluation", "normalized"),
        ("AZ", "LJ", "LS", "OK", "all"),
        (0, 6, 7, 8, 9, 10),
    ):

        def include(k):
            if (ds != "all" and ds != k[0]) or (size and size != k[1]):
                return False
            if scope == "normalized":
                return catalog[k]["valid"] == "non_simple"
            return (
                catalog[k]["valid"] == "ok"
                and (scope == "simple" or active[k])
                and (scope != "evaluation" or k[2] >= 10)
            )

        groups = [g for k, g in table.items() if include(k)]
        if not groups:
            continue
        both = [g for g in groups if all(r["assessment"] == "OK" for r in g.values())]
        for alg in ALGOS:
            meta = dict(
                scope=scope,
                ds=ds,
                size=size or "all",
                algorithm=alg,
                inputs=len(groups),
            )
            pair = [
                (g[alg, 16], g[alg, 32])
                for g in groups
                if all(g[alg, t]["assessment"] == "OK" for t in TEAMS)
            ]
            row = dict(meta, **ratios(pair))
            for t in TEAMS:
                count = Counter(g[alg, t]["assessment"] for g in groups)
                for status in (
                    "OK",
                    "TIMEOUT",
                    "UNVERIFIED",
                    "MISMATCH",
                    "CRASH",
                    "WATCHDOG",
                ):
                    row[f"{status}_{t}"] = count[status]
                for field in ("prep", "ms", "init", "dcs_ms", "search", "write"):
                    row[f"{field}_{t}"] = (
                        round(
                            sum(float(p[t == 32][field] or 0) for p in pair)
                            / len(pair),
                            4,
                        )
                        if pair
                        else ""
                    )
            results.append(row)
            common = dict(meta, **ratios([(g[alg, 16], g[alg, 32]) for g in both]))
            for t in TEAMS:
                compared = ratios([(g["gf", t], g[alg, t]) for g in both])
                for field in ("speed", "inclusive", "search", "faster"):
                    common[f"gf_over_engine_{field}_{t}"] = compared[field]
                if scope == "evaluation" and both:
                    means = dict(meta, threads=t, n=len(both))
                    for field in (
                        "prep",
                        "ms",
                        "init",
                        "dcs_ms",
                        "search",
                        "write",
                        "rss_kb",
                    ):
                        means[field] = round(
                            sum(float(g[alg, t][field] or 0) for g in both) / len(both),
                            5,
                        )
                    stages.append(means)
            comparisons.append(common)
            if ds != "all" or size or scope != "active":
                continue
            for a, b in pair:
                x, y = float(a["ms"]), float(b["ms"])
                if y > x:
                    regressions.append(
                        dict(
                            algorithm=alg,
                            ds=a["ds"],
                            size=a["size"],
                            q=a["q"],
                            rank=a["rank"],
                            ms16=x,
                            ms32=y,
                            delta=round(y - x, 3),
                            large=int(y > 1.2 * x and y > x + 10),
                        )
                    )
    write(dest / "scaling.csv", results)
    write(dest / "common.csv", comparisons)
    write(
        dest / "regressions.csv",
        sorted(regressions, key=lambda r: -r["delta"]),
        "algorithm ds size q rank ms16 ms32 delta large".split(),
    )
    write(dest / "stages.csv", stages)
    return table


def compare_native(dest, table, name):
    rows = read(dest / (name + ".csv"))
    first = {}
    for k in sorted(catalog):
        if active.get(k) and catalog[k]["valid"] == "ok":
            first.setdefault(k[:2], k)
    expected = set(product(first.values(), ("tf", "sb"), TEAMS))
    assert len(rows) == len(expected) == 80
    assert {(key(r), r["algorithm"], int(r["threads"])) for r in rows} == expected
    assert len({r["binary"] for r in rows}) == 1
    pair = defaultdict(list)
    for r in rows:
        k = key(r)
        r["assessment"] = validate(r, native=True)
        controls = [x for x in table[k].values() if x["assessment"] == "OK"]
        r["count_check"] = ""
        if r["status"] == "OK":
            r["count_check"] = (
                "UNVERIFIED"
                if not controls
                else "OK"
                if answer(controls[0]) == answer(r)
                else "MISMATCH"
            )
            if r["assessment"] == "OK":
                r["assessment"] = r["count_check"]
        a, t = r["algorithm"], int(r["threads"])
        new = table[k][a, t]
        assert r["rep"] == "0"
        if r["assessment"] == new["assessment"] == "OK":
            pair[a, t].append((r, new))
    print(name, Counter(r["assessment"] for r in rows))
    write(dest / (name + "_checked.csv"), rows, COLUMNS + ["assessment", "count_check"])
    for a, t in product(("tf", "sb"), TEAMS):
        print(a, t, ratios(pair[a, t]))
    return {(key(r), r["algorithm"], int(r["threads"])): r for r in rows}


def native_summary(dest, table, runs):
    inputs = sorted(next(iter(runs.values())))
    runs["indexed"] = {(k, a, t): table[k][a, t] for k, a, t in inputs}
    rows = []
    for base, new in (("before", "after"), ("before", "indexed"), ("after", "indexed")):
        if base not in runs or new not in runs:
            continue
        for alg, t in product(("tf", "sb"), TEAMS):
            cohort = [i for i in inputs if i[1:] == (alg, t)]

            def ok(label, i):
                return runs[label][i]["assessment"] == "OK"

            pairs = [
                (runs[base][i], runs[new][i])
                for i in cohort
                if ok(base, i) and ok(new, i)
            ]
            row = dict(
                base=base,
                new=new,
                algorithm=alg,
                threads=t,
                attempted=len(cohort),
                base_ok=sum(ok(base, i) for i in cohort),
                new_ok=sum(ok(new, i) for i in cohort),
                **ratios(pairs),
            )
            del row["search"]
            row["paired_datasets"] = "+".join(sorted({x["ds"] for x, _ in pairs}))
            for field in ("ms", "prep"):
                for index, which in enumerate(("base", "new")):
                    row[which + "_" + field] = (
                        round(
                            sum(float(pair[index][field]) for pair in pairs)
                            / len(pairs),
                            4,
                        )
                        if pairs
                        else ""
                    )
            rows.append(row)
    if rows:
        write(dest / "native.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--export", type=Path, help="root containing one JSON directory per run"
    )
    parser.add_argument("--dest", type=Path, default=HERE)
    parser.add_argument("--native", nargs="*", default=[])
    args = parser.parse_args()
    dest = args.dest
    dest.mkdir(exist_ok=True)
    catalog = {key(r): r for r in read(MANIFEST / "catalog.csv")}
    active = {
        key(r): int(r["expected_applied"]) for r in read(MANIFEST / "eligibility.csv")
    }
    audit = {
        r["ds"]: (int(r["base"]), int(r["updates"]))
        for r in read(MANIFEST / "audit.csv")
    }
    if args.export:
        for run in ["main"] + args.native:
            export(args.export / run, dest / (run + ".csv"))
    main = read(dest / "main.csv")
    assert len({r["binary"] for r in main}) == 1
    data = summarize(main, dest)
    if args.native:
        native_summary(
            dest, data, {run: compare_native(dest, data, run) for run in args.native}
        )
