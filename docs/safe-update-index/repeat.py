"""Repeat every active 16-to-32 regression, without changing the original sample."""

import argparse
from pathlib import Path
from statistics import median
import matrix
import report


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path, default=report.HERE)
    p.add_argument("--run", type=Path, nargs=3, metavar=("DATA", "EXE", "OUT"))
    opts = p.parse_args()
    dest = opts.dest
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
    cases = report.read(dest / "regressions.csv")
    if not cases:
        print("No active regressions to repeat")
        return
    controls = {
        (report.key(r), r["algorithm"]): r
        for r in report.read(dest / "assessed.csv")
        if r["assessment"] == "OK" and r["threads"] == "16"
    }
    trials = dest / "repeats.csv"
    if opts.run:
        data, exe, out = opts.run
        matrix.opts = argparse.Namespace(
            data=data, resident=False, mode="safe_parallel", seconds=6, limit=0
        )
        out.mkdir(exist_ok=True)
        binary = matrix.digest(exe)
        for rep in range(4):
            for i, case in enumerate(cases):
                k, algo = report.key(case), case["algorithm"]
                control = controls[k, algo]
                assert control["binary"] == binary
                for t in (16, 32) if (i + rep) % 2 == 0 else (32, 16):
                    matrix.run(
                        int(control["node"]),
                        report.catalog[k],
                        algo,
                        t,
                        rep,
                        {},
                        (out, exe, binary),
                    )
        report.export(out, trials)
    groups = {(report.key(c), c["algorithm"]): {} for c in cases}
    for r in report.read(trials):
        k = report.key(r), r["algorithm"]
        control = controls[k]
        assert control["binary"] == r["binary"] and control["node"] == r["node"]
        if r["status"] == "OK":
            assert report.validate(r) == "OK"
            assert report.answer(r) == report.answer(control)
        slot = int(r["rep"]), int(r["threads"])
        assert slot not in groups[k]
        groups[k][slot] = r
    rows = []
    for case in cases:
        group = groups[report.key(case), case["algorithm"]]
        assert len(group) == 8
        pairs = [
            (group[i, 16], group[i, 32])
            for i in range(4)
            if group[i, 16]["status"] == group[i, 32]["status"] == "OK"
        ]
        row = dict(case, **report.ratios(pairs))
        for j, t in enumerate(report.TEAMS):
            row[f"median_ms_{t}"] = (
                round(median(float(g[j]["ms"]) for g in pairs), 4) if pairs else ""
            )
        rows.append(row)
    report.write(dest / "rechecked.csv", rows)


if __name__ == "__main__":
    main()
