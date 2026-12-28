"""Rebuild the development sources and optionally rerun a recorded experiment.

Run in the scratch directory after setup. The failed brakef implementation
is intentionally excluded. All valid pilot controls use the older common
objects, as they did during development.
"""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys


def read(file):
    with open(file) as src:
        return list(csv.DictReader(src))


def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def sources():
    assert sha("candidate.cpp") == "3caa6c990bd2d3569ae5c53220b4528fef3357961fd32f17a09168bbc1d2204c"
    shutil.copyfile("candidate.cpp", "start.cpp")
    for r in read(here / "sources.csv"):
        v, p = r["variant"], r["parent"]
        output = Path(v + ".cpp")
        if not output.exists():
            sp.run(
                ["patch", "-s", "-o", output, p + ".cpp", "-i", here / "patches" / (v + ".diff")],
                check=True,
            )
        assert sha(output) == r["sha256"], v


def run(name):
    data = read(here / (name + ".csv"))
    binaries = list(dict.fromkeys(r["binary"] for r in data if r["binary"] != "brakef"))
    build = [b[:-1] for b in binaries if b != "candidatef"]
    sp.run(["./cc-fast", *build], check=True)
    sp.run(["./linkfast", *build], check=True)
    select = name in ("azfirst", "oldblend", "lsprobe", "lsfirst", "lsconfirm")
    hi = 100 if select else max(int(r["rank"]) for r in data) + 1
    ds = data[0]["ds"]
    threads = ",".join(sorted(set(r["t"] for r in data)))
    reps = str(1 + max(int(r["rep"]) for r in data))
    args = [
        sys.executable,
        "control.py" if select else "screen.py",
        "pilot-" + name,
        ",".join(binaries),
        ds,
        f"0:{hi}",
        threads,
        data[0]["cap"],
        "0",
        reps,
    ]
    sp.run(args, env=dict(os.environ, SELECT="previous"), check=True)
    with open("pilot-" + name + ".csv", "w") as f:
        sp.run([sys.executable, "adapt_export.py", "pilot-" + name], stdout=f, check=True)


if __name__ == "__main__":
    here = Path(__file__).parent.resolve()
    parser = argparse.ArgumentParser()
    parser.add_argument("experiments", nargs="*")
    args = parser.parse_args()
    sources()
    for item in args.experiments:
        run(item)
