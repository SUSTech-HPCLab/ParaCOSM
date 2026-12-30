"""Check per-insertion evidence and physical writeback on real graph prefixes."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def check(exe, data, r, threads, algo, path, mode="safe_parallel", node=0, layout=None, verify=False,
          limit=4096, seconds=30):
    query = data / r["path"]
    assert hashlib.sha256(query.read_bytes()).hexdigest() == r["sha256"]
    cpus = [str((node + i // 16) * 48 + 2 * (i % 16)) for i in range(threads)]
    if layout:
        # The integration run uses the spare eight cores of each socket.
        cpus = [str((node + i // 8) * 48 + 32 + 2 * (i % 8)) for i in range(threads)]
    env = dict(
        os.environ,
        PCSM_SAFE_VERIFY="1",
        PCSM_SAFE_TRACE=str(path),
        OMP_NUM_THREADS=str(threads),
        OMP_DYNAMIC="FALSE",
        OMP_PROC_BIND="true",
        GOMP_CPU_AFFINITY=" ".join(cpus),
    )
    if layout:
        if not verify:
            env.pop("PCSM_SAFE_VERIFY")
        env["PCSM_SAFE_DCS"] = layout
    cmd = [
        "taskset",
        "-c",
        ",".join(cpus),
        exe.resolve(),
        data / "exp" / (r["ds"] + ".bin"),
        query,
        str(threads),
        str(limit),
        str(seconds),
        mode,
        algo,
    ]
    path.unlink(missing_ok=True)
    p = subprocess.run(cmd, env=env, text=True, capture_output=True, timeout=seconds + 120)
    meta = dict(
        ds=r["ds"],
        size=r["size"],
        q=r["q"],
        rank=r["rank"],
        algorithm=algo,
        threads=threads,
    )
    if p.returncode == -14:
        return dict(meta, status="TIMEOUT")
    if p.returncode or "DONE " not in p.stdout:
        raise RuntimeError((meta, p.returncode, p.stdout[-500:], p.stderr[-500:]))
    summary = dict(re.findall(r"(\w+)=(\S+)", p.stdout))
    if verify:
        assert f"Verified graph edges={summary['final']}" in p.stdout
    trace = path.read_bytes()
    lines = [tuple(map(int, line.split())) for line in trace.splitlines()]
    assert int(summary["edges"]) == limit and int(summary["neg"]) == 0
    if mode == "safe_parallel":
        assert len(lines) == int(summary["applied"])
        if layout and lines:
            assert summary["columns"] == layout
    previous = -1
    total = changed = 0
    for index, hits, neg in lines:
        assert previous < index < limit and neg == 0 and total <= hits
        changed += hits > total
        total, previous = hits, index
    assert total == int(summary["pos"]) and changed == int(summary["changed"])
    return dict(
        meta,
        status="OK",
        applied=len(lines),
        changed=changed,
        pos=total,
        final=summary["final"],
        sha256=hashlib.sha256(trace).hexdigest(),
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("exe", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with (args.data / "eligibility.csv").open() as f:
        active = {
            (r["ds"], r["size"], r["rank"])
            for r in csv.DictReader(f)
            if r["valid"] == "ok" and int(r["expected_applied"])
        }
    samples = {}
    with (args.data / "catalog.csv").open() as f:
        for r in csv.DictReader(f):
            if (r["ds"], r["size"], r["rank"]) in active:
                samples.setdefault((r["ds"], r["size"]), r)
    assert len(samples) == 20
    fields = "ds size q rank algorithm threads status applied changed pos final sha256".split()
    with TemporaryDirectory() as temp, args.output.open("w", newline="") as output:
        writer = csv.DictWriter(output, fields, lineterminator="\n")
        writer.writeheader()
        for r in samples.values():
            answers = set()
            for t in (16, 32):
                for a in ("gf", "tf", "sb"):
                    row = check(args.exe, args.data, r, t, a, Path(temp) / "trace")
                    if row["status"] == "OK":
                        answers.add((row["sha256"], row["final"]))
                    writer.writerow(row)
                    output.flush()
            assert len(answers) <= 1, (r, answers)


if __name__ == "__main__":
    main()
