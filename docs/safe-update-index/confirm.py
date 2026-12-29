"""Resolve singleton completions without changing the six-second sample."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess
from report import answer, key, read


def main():
    p = argparse.ArgumentParser()
    p.add_argument("data", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("assessed", type=Path)
    p.add_argument("output", type=Path)
    opts = p.parse_args()
    cpus = [str(i * 48 + j * 2) for i in range(4) for j in range(16, 24)]
    env = dict(
        os.environ,
        OMP_NUM_THREADS="32",
        OMP_PROC_BIND="true",
        OMP_DYNAMIC="FALSE",
        GOMP_CPU_AFFINITY=" ".join(cpus),
    )
    catalog = {key(r): r for r in read(opts.data / "catalog.csv")}
    with opts.output.open("w", newline="") as out:
        fields = "ds size rank q algorithm threads cap status applied changed pos neg final".split()
        writer = csv.DictWriter(out, fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for r in read(opts.assessed):
            if r["assessment"] != "UNVERIFIED":
                continue
            query = opts.data / catalog[key(r)]["path"]
            assert (
                hashlib.sha256(query.read_bytes()).hexdigest()
                == catalog[key(r)]["sha256"]
            )
            assert hashlib.sha256(opts.exe.read_bytes()).hexdigest() == r["binary"]
            for alg in ("gf", "tf", "sb"):
                command = [
                    "taskset",
                    "-c",
                    ",".join(cpus),
                    opts.exe.resolve(),
                    opts.data / "exp" / (r["ds"] + ".bin"),
                    query,
                    "32",
                    "0",
                    "60",
                    "safe_parallel",
                    alg,
                ]
                result = subprocess.run(
                    command, env=env, text=True, capture_output=True, timeout=160
                )
                if result.returncode or "DONE " not in result.stdout:
                    raise RuntimeError((key(r), alg, result.returncode, result.stderr))
                summary = dict(re.findall(r"(\w+)=(\S+)", result.stdout))
                assert answer(summary) == answer(r)
                assert (summary["applied"], summary["final"]) == (
                    r["applied"],
                    r["final"],
                )
                writer.writerow(dict(r, algorithm=alg, threads=32, cap=60, status="OK"))
                out.flush()


if __name__ == "__main__":
    main()
