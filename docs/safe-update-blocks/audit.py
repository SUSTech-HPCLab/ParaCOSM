"""Validate machine measurements, independent endpoint counts and full delta traces."""
import argparse
from pathlib import Path
import sys

from study import BUDGET, read
from sweep import key
import uncapped
sys.path.insert(0, str(BUDGET))
from verify import verify as check_tables


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--trace", type=Path, help="run the raw-count diagnostic executable")
    parser.add_argument("--data", type=Path)
    args = parser.parse_args()
    extra = {key(row) for row in read(args.dest / "plans.csv")}
    if args.trace:
        uncapped.run(args.data, args.trace, args.dest / "trials.csv", args.dest, extra)
        return
    binaries = [
        ("trials", dict(ref="before", work="release")),
        ("repeat-trials", dict(ref="before", work="release")),
        ("ablation-trials", dict(unshared="unshared", release="release")),
    ]
    check_tables(args.dest, BUDGET, binaries, extra)


if __name__ == "__main__":
    main()
