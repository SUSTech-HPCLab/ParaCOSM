"""Check cumulative traces on new completions and the unicyclic follow-up."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from results import active, catalog, key, read, write, report


COUNTS = ["pos", "neg", "changed", "edges", "final", "applied", "wraps", "at_cap"]


def trial(args, row, trace, exe, layout):
    cpus = [str(48 * (j // 8) + 32 + 2 * (j % 8)) for j in range(32)]
    data, query = args.data, args.data / catalog[key(row)]["path"]
    assert sha256(query.read_bytes()).hexdigest() == catalog[key(row)]["sha256"]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "PCSM_"))}
    env.update(
        OMP_NUM_THREADS="32",
        OMP_PROC_BIND="true",
        OMP_DYNAMIC="FALSE",
        GOMP_CPU_AFFINITY=" ".join(cpus),
        PCSM_SAFE_TRACE=str(trace),
        PCSM_SAFE_DCS=layout,
    )
    cmd = [
        "taskset",
        "-c",
        ",".join(cpus),
        exe.resolve(),
        data / "exp" / (row["ds"] + ".bin"),
        query,
        "32",
        "0",
        str(args.seconds),
        "safe_parallel",
        "sb",
    ]
    result = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=args.seconds + 90)
    if result.returncode == -14 and "READY " in result.stdout:
        return "TIMEOUT"
    assert result.returncode == 0 and "DONE " in result.stdout, result.stderr[-400:]
    fields = dict(re.findall(r"(\w+)=(\S+)", result.stdout))
    for field in COUNTS:
        if field not in row:
            row[field] = fields[field]
        assert fields[field] == row[field], (row, field, fields)
    base, updates = report.audit[row["ds"]]
    assert int(row["applied"]) == active[key(row)] and int(row["final"]) == base + active[key(row)]
    assert int(row["edges"]) == updates and row["neg"] == "0"
    assert int(row["applied"]) == sum(1 for _ in trace.open())
    return sha256(trace.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    for field in ("data", "before", "after", "folder"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--cycles", action="store_true")
    parser.add_argument(
        "--seconds", type=int, default=90, help="retry timed-out traces at a higher limit"
    )
    args = parser.parse_args()
    if args.cycles:
        from rings import selection

        picked, costs = selection(args.data)
        path = args.folder / "ring-traces.csv"
        previous = {key(r): r for r in read(path)} if path.exists() else {}
        completed = []
        with TemporaryDirectory() as tmp:
            for k in sorted(picked, key=lambda k: -costs[k]):
                if picked[k] != "unicyclic":
                    continue
                if k in previous and "TIMEOUT" not in previous[k].values():
                    r = previous[k]
                else:
                    r = {f: catalog[k][f] for f in ("ds", "size", "rank", "q")}
                    for layout, exe in [("auto", args.after), ("byte", args.before)]:
                        r[layout] = trial(args, r, Path(tmp) / layout, exe, layout)
                if "TIMEOUT" not in (r["byte"], r["auto"]):
                    assert r["byte"] == r["auto"], r
                print(r, flush=True)
                completed.append(r)
                write(path, completed, ["ds", "size", "rank", "q", *COUNTS, "byte", "auto"])
        return
    proved = {key(r) for r in read(args.folder / "exact.csv") if r["status"] == "OK"}
    auto, old = {}, set()
    for r in read(args.folder / "trials.csv"):
        if r["status"] == "OK" and r["valid"] == "ok":
            if r["layout"] == "byte":
                old.add(key(r))
            else:
                auto[key(r)] = r
    path = args.folder / "confirmed.csv"
    previous = {key(r): r for r in read(path)} if path.exists() else {}
    results = []
    columns = "ds size rank q byte auto".split()
    with TemporaryDirectory() as tmp:
        for k in sorted(auto.keys() - old - proved):
            row = auto[k]
            record = {field: row[field] for field in columns[:4]}
            if k in previous and "TIMEOUT" not in previous[k].values():
                record = previous[k]
                assert record["q"] == row["q"]
            else:
                for layout, exe in [("auto", args.after), ("byte", args.before)]:
                    record[layout] = trial(args, row, Path(tmp) / layout, exe, layout)
                assert record["auto"] != "TIMEOUT" and record["byte"] in ("TIMEOUT", record["auto"]), (
                    record
                )
            print(record, flush=True)
            results.append(record)
    write(path, results, columns)


if __name__ == "__main__":
    main()
