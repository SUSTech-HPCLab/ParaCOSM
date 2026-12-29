"""Independent crossover experiment. Both repetitions must finish for a timing pair."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--export", type=Path)
    parser.add_argument("--dest", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument(
        "--release",
        action="store_true",
        help="check the integrated executable on the native sample",
    )
    parser.add_argument(
        "--release-hash",
        type=Path,
        default=report.HERE / "qualification/release.sha256",
    )
    args = parser.parse_args()
    prefix = "release-" if args.release else ""
    if args.release:
        report.COLUMNS = [*report.COLUMNS, "layout", "columns"]
        expected_hash = args.release_hash.read_text().split()[0]
        native = {
            (report.key(r), r["algorithm"], int(r["threads"])): r
            for r in report.read(args.dest / "after.csv")
        }
    report.catalog = {
        report.key(r): r for r in report.read(report.MANIFEST / "catalog.csv")
    }
    report.active = {
        report.key(r): int(r["expected_applied"])
        for r in report.read(report.MANIFEST / "eligibility.csv")
    }
    report.audit = {
        r["ds"]: (int(r["base"]), int(r["updates"]))
        for r in report.read(report.MANIFEST / "audit.csv")
    }
    data = defaultdict(dict)
    controls = {
        report.key(r): report.answer(r)
        for r in report.read(args.dest / "assessed.csv")
        if r["assessment"] == "OK"
    }
    for name in ("byte", "bits"):
        f = prefix + name
        if args.export:
            report.export(args.export / f, args.dest / (f + ".csv"))
        rows = report.read(args.dest / (f + ".csv"))
        print(name, Counter(r["status"] for r in rows))
        for r in rows:
            q = report.key(r)
            if r["status"] == "OK":
                assert report.validate(r) == "OK", r
                assert report.answer(r) == controls.setdefault(q, report.answer(r)), r
            k = (q, r["algorithm"], int(r["threads"]))
            if args.release:
                assert r["binary"] == expected_hash and r["layout"] == name
                assert r["node"] == native[k]["node"]
                assert r["status"] in {"OK", "TIMEOUT"}
                if r["status"] == "OK":
                    assert r["columns"] == name
            slot = name, int(r["rep"])
            assert slot not in data[k]
            data[k][slot] = r
    result, scaling = [], []
    assert len(data) == (80 if args.release else 320) and all(
        len(group) == 4 for group in data.values()
    )
    for dataset in ("AZ", "LJ", "LS", "OK", "all"):
        for algorithm in ("tf", "sb"):
            queries = {
                q for q, a, _ in data if a == algorithm and dataset in ("all", q[0])
            }
            complete = [
                q
                for q in sorted(queries)
                if all(
                    r["status"] == "OK"
                    for t in report.TEAMS
                    for r in data[q, algorithm, t].values()
                )
            ]
            scale = dict(
                ds=dataset, algorithm=algorithm, attempted=len(queries), n=len(complete)
            )
            for name in ("byte", "bits"):
                times = {
                    t: [
                        sum(float(data[q, algorithm, t][name, i]["ms"]) for i in (0, 1))
                        / 2
                        for q in complete
                    ]
                    for t in report.TEAMS
                }
                for t in report.TEAMS:
                    scale[f"{name}_ms_{t}"] = (
                        round(sum(times[t]) / len(complete), 5) if complete else ""
                    )
                scale[name + "_faster32"] = sum(
                    x > y for x, y in zip(times[16], times[32])
                )
                scale[name + "_speed"] = (
                    round(sum(times[16]) / sum(times[32]), 5) if complete else ""
                )
            scaling.append(scale)
            for t in report.TEAMS:
                groups = [
                    g
                    for (q, a, threads), g in data.items()
                    if (dataset in ("all", q[0])) and a == algorithm and threads == t
                ]
                both = [
                    g for g in groups if all(r["status"] == "OK" for r in g.values())
                ]
                row = dict(
                    ds=dataset,
                    algorithm=algorithm,
                    threads=t,
                    attempted=len(groups),
                    pairs=len(both),
                )
                for name in ("byte", "bits"):
                    row[name + "_ok"] = sum(
                        g[name, rep]["status"] == "OK" for g in groups for rep in (0, 1)
                    )
                for field in ("dcs_ms", "init", "search", "ms"):

                    def total(group, name):
                        return sum(float(group[name, i][field]) for i in (0, 1))

                    old = [total(g, "byte") / 2 for g in both]
                    new = [total(g, "bits") / 2 for g in both]
                    row[field + "_faster"] = sum(x > y for x, y in zip(old, new))
                    row[field + "_byte"] = (
                        round(sum(old) / len(both), 5) if both else ""
                    )
                    row[field + "_bits"] = (
                        round(sum(new) / len(both), 5) if both else ""
                    )
                    row[field + "_ratio"] = (
                        round(sum(old) / sum(new), 5) if sum(new) else ""
                    )
                result.append(row)
    report.write(args.dest / (prefix + "packed.csv"), result)
    report.write(args.dest / (prefix + "packed-scaling.csv"), scaling)


if __name__ == "__main__":
    main()
