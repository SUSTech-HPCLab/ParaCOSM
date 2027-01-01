"""Independent large-count oracles for both factorizations and batch IPC."""

import csv
from math import perm
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(root, kernel, size, degree, centers):
    data, updates = root / "data", root / "updates"
    queries = root / "queries"
    queries.mkdir()
    query = queries / "Q_1"
    first = centers + 1
    # Fixed hub 0 reaches one new leaf at each step. In the second
    # graph a choice of any one secondary hub is also required.
    hubs = 2 if centers else 1
    with query.open("w") as f:
        for v in range(degree + hubs):
            print("v", v, 0, file=f)
        for i in range(hubs):
            for v in range(hubs, degree + hubs):
                print("e", i, v, i + 1, file=f)
    with data.open("w") as f:
        for i in range(first + size):
            print("v", i, 0, file=f)
        for i in range(1, first):
            for v in range(first, first + size):
                print("e", i, v, 2, file=f)
        if not centers:
            print("e 0 1 1", file=f)
    start = 0 if centers else 1
    updates.write_text("".join(f"e 0 {v} 1\n" for v in range(first + start, first + size)))
    trace = root / "trace"
    cmd = [
        sys.argv[1],
        "-d",
        data,
        "-u",
        updates,
        "-t",
        "4",
        "-a",
        "parallel_turboflux",
        "-m",
        "safe_parallel",
        "--report-initial",
        "0",
        "--auto-tuning",
        "0",
        "--print-prep",
        "0",
    ]
    env = dict(os.environ, PCSM_SAFE_DCS="cost", PCSM_SAFE_TRACE=str(trace))
    total = max(centers, 1) * perm(size, degree)
    assert total > 2**64
    for cap in (2**32 - 1, 7):
        out = subprocess.check_output(
            cmd + ["-q", query, "--max-results", str(cap)], env=env, text=True, timeout=25
        )
        expected = []
        running = last = large = 0
        for j, n in enumerate(range(start + 1, size + 1)):
            count = max(centers, 1) * perm(n, degree)
            delta = count - last
            large += delta >= 2**64
            running += delta if cap == 2**32 - 1 else min(delta, cap)
            last = count
            expected.append(f"{j} {running} 0")
        assert large and f"algorithm={kernel} " in out, out
        assert f"{running} positive matches." in out and trace.read_text().splitlines() == expected
        if cap == 2**32 - 1:
            assert f"wide_updates={large} " in out and running == total
    dest = root / "results.csv"
    subprocess.run(cmd + ["--query-dir", queries, "--csv-out", dest], env=env, check=True, timeout=25)
    with dest.open() as f:
        rows = list(csv.reader(f))
    assert len(rows) == 1 and rows[0][2] == str(total), rows


if __name__ == "__main__":
    for case in (("quotient", 9000, 7, 0), ("separator", 21000, 5, 20)):
        with TemporaryDirectory() as tmp:
            run(Path(tmp), *case)
