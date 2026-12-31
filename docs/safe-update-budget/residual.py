"""24-second diagnostics for the remaining LSBench 9/10-vertex timeouts.

Run only after a file has a primary result. Line buffering exposes the
plan record even if the alarm subsequently interrupts the pipeline.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import re
import subprocess
import time

from analyze import EXTRA, prior, key, catalog, read, write
from sweep import matrix


def target(r):
    return (r["ds"] == "LS" and int(r["size"]) in (9, 10) and r["algorithm"] == "tf"
            and str(r["threads"]) == "32" and r["status"] == "TIMEOUT")


def measure(data, root, dest):
    folder = root / "residual"
    folder.mkdir(exist_ok=True)
    paths = sorted((root / "work").glob("LS-*-tf-32-0.json"))
    cases = sorted(key(r) for r in map(lambda p: json.loads(p.read_text()), paths) if target(r))
    exe = (root / "release").resolve()
    binary = matrix.digest(exe)
    cpus = [str((4+i//8)*48 + 32 + 2*(i%8)) for i in range(32)]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "PCSM_"))}
    env.update(OMP_NUM_THREADS="32", OMP_DYNAMIC="FALSE", OMP_PROC_BIND="true",
               GOMP_CPU_AFFINITY=" ".join(cpus), PCSM_SAFE_DCS="cost")
    rows = []
    for k in cases:
        p = folder / f"{k[1]}-{k[2]}.json"
        if p.exists():
            rows.append(json.loads(p.read_text()))
            continue
        query = data / catalog[k]["path"]
        assert matrix.digest(query) == catalog[k]["sha256"]
        command = ["taskset", "-c", ",".join(cpus), "stdbuf", "-oL", exe, data / "exp/LS.bin",
                   query, "32", "0", "24", "safe_parallel", "tf"]
        start = time.monotonic()
        result = subprocess.run(command, env=env, capture_output=True, text=True, timeout=144)
        assert "READY " in result.stdout and result.returncode in (0, -14), (k, result)
        r = dict(catalog[k], variant="work", algorithm="tf", threads=32, node=4, rep=0,
                 binary=binary, layout="cost", resident=False, mode="safe_parallel", limit=0,
                 cap=24, wall=round(time.monotonic()-start, 5),
                 status="OK" if not result.returncode else "TIMEOUT")
        for line in result.stdout.splitlines():
            if line.startswith(("PREP ", "READY ", "DONE ", "Parallel ", "Index ", "Accounting ")):
                for name, value in re.findall(r"(\w+)=(\S+)", line):
                    r["kernel" if name == "algorithm" else name] = value
        assert r["status"] == "TIMEOUT" or "ms" in r
        p.write_text(json.dumps(r))
        rows.append(r)
        print(k, r["status"], r.get("visits"), r.get("terms"), r.get("ms"), flush=True)
    write(dest / "residual.csv", rows, list(dict.fromkeys(prior.FIELDS + EXTRA)))


def report(dest):
    main = [r for r in read(dest / "trials.csv") if r["variant"] == "work"]
    expected = {key(r) for r in main if target(r)}
    rows = read(dest / "residual.csv")
    assert {key(r) for r in rows} == expected and len(rows) == len(expected)
    answers = {key(r): prior.signature(r) for r in main if r["status"] == "OK"}
    for r in rows:
        assert r["sha256"] == catalog[key(r)]["sha256"] and r["binary"] == main[0]["binary"]
        assert r["algorithm"] == "tf" and r["node"] == "4" and r["threads"] == "32"
        assert prior.validate(r, seconds=24) in ("OK", "TIMEOUT")
        if r["status"] == "OK" and key(r) in answers:
            assert prior.signature(r) == answers[key(r)]
    print(Counter((r["size"], r["status"], bool(r["visits"]), bool(int(r["bindings"] or 0)))
                  for r in rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    p.add_argument("--data", type=Path)
    p.add_argument("--root", type=Path)
    args = p.parse_args()
    if args.data:
        measure(args.data, args.root, args.dest)
    else:
        report(args.dest)
