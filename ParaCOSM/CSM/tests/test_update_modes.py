"""Check --query-dir dispatch, per-query isolation and high-degree writeback."""
import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(exe, root):
    queries = root / "queries"
    queries.mkdir()
    # The center exceeds Graph's hash threshold before the closing edge.
    # PCSM_SAFE_VERIFY checks that the cached lookup sees the new neighbor.
    vertices = "v 0 0\nv 1 1\nv 2 2\n"
    path = "e 0 1 0\ne 1 2 0\n"
    close = "e 0 2 0\n"
    (root / "data").write_text(
        vertices + "".join(f"v {v} 3\n" for v in range(3, 73)) +
        path + "".join(f"e 0 {v} 0\n" for v in range(3, 73))
    )
    (root / "stream").write_text(close)
    (queries / "a_triangle").write_text(vertices + path + close)
    (queries / "b_path").write_text(vertices + close + "e 1 2 0\n")
    for mode in ("safe_parallel", "safe_tf", "safe_omp", "taskflow", "batch_all", "versioned"):
        output = root / (mode + ".csv")
        subprocess.run(
            [exe, "--query-dir", queries, "--csv-out", output, "-d", root / "data",
             "-u", root / "stream", "-a", "parallel_graphflow", "-m", mode,
             "-t", "16", "--auto-tuning", "0", "--report-initial", "0", "--time-limit", "10"],
            env=dict(os.environ, PCSM_SAFE_VERIFY="1", OMP_WAIT_POLICY="PASSIVE"),
            check=True, timeout=35,
        )
        with output.open(newline="") as f:
            results = [row[1:4] for row in csv.reader(f)]
        expected = [[name, "1", mode] for name in ("a_triangle", "b_path")]
        if results != expected:
            raise AssertionError((results, expected))


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        check(sys.argv[1], Path(temp))
