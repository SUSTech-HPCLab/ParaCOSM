"""Compare all three executions byte-for-byte, separately from timing."""

import csv
import hashlib
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

patterns = [("old", 32), ("new", 16), ("new", 32)]


def check(r):
    name = r["path"][3:].replace("/", "-")
    first = None
    for exe, t in patterns:
        stem = Path("all_checks") / (name + "-" + exe + "-" + str(t))
        trace = stem.with_suffix(".trace")
        logfile = stem.with_suffix(".log")
        env = dict(os.environ, PCSM_SAFE_VERIFY="1", PCSM_SAFE_TRACE=str(trace))
        with logfile.open("w") as log:
            subprocess.run(
                ["./fixed-bench", exe, r["path"], str(t), "safe_parallel", r["node"]],
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        s = logfile.read_text()
        n = int(r["applied"])
        assert "Verified graph edges=" + str(2199067 + n) in s
        assert f"applied={n} " in s and r["positive"] + " positive matches." in s.splitlines()
        raw = trace.read_bytes()
        assert raw.count(b"\n") == n
        if first is None:
            first = raw
        assert raw == first, name
        stem.with_suffix(".sha256").write_text(hashlib.sha256(raw).hexdigest() + "\n")
        if exe == "new":
            trace.unlink()
    print("PASS", name, n, hashlib.sha256(first).hexdigest(), flush=True)


def lane(node):
    for r in csv.DictReader(open("previous/distinct100.csv")):
        if int(r["node"]) == node:
            check(r)


if __name__ == "__main__":
    Path("all_checks").mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lane, [0, 2, 4, 6]))
