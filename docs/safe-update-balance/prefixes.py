"""Replay 4096 physical updates in each cell with trace and graph verification on."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

from results import catalog, key, read, STUDY
from check_trace import check


def main():
    parser = argparse.ArgumentParser()
    for arg in ("data", "exe", "dest"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    reference = [r for r in read(STUDY / "real-trace.csv") if r["algorithm"] in ("tf", "sb")]
    assert len(reference) == 80 and all(r["status"] == "OK" for r in reference)
    with TemporaryDirectory() as folder, args.dest.open("w", newline="") as out:
        writer = csv.DictWriter(out, list(reference[0]), lineterminator="\n")
        writer.writeheader()
        for row in reference:
            r = check(
                args.exe,
                args.data,
                catalog[key(row)],
                int(row["threads"]),
                row["algorithm"],
                Path(folder) / "trace",
                node=4,
                layout="auto",
                verify=True,
            )
            assert {k: str(v) for k, v in r.items()} == row, (r, row)
            writer.writerow(r)
            out.flush()
            print(key(row), row["threads"], row["algorithm"], "PASS", flush=True)


if __name__ == "__main__":
    main()
