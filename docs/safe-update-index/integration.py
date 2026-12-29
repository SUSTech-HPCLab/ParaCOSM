"""Check the integrated byte and bitset switch against the frozen traces."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv

from report import read, key
from check_trace import check


def main():
    p = argparse.ArgumentParser()
    p.add_argument("data", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("control", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    catalog = {key(r): r for r in read(args.data / "catalog.csv")}
    controls = [r for r in read(args.control) if r["algorithm"] in ("tf", "sb")]
    assert len(controls) == 80
    with TemporaryDirectory() as td, args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, [*controls[0], "layout"], lineterminator="\n")
        writer.writeheader()
        for r in controls:
            for layout in ("byte", "bits"):
                result = check(
                    args.exe,
                    args.data,
                    catalog[key(r)],
                    int(r["threads"]),
                    r["algorithm"],
                    Path(td) / "trace",
                    node=2,
                    layout=layout,
                )
                writer.writerow({**result, "layout": layout})
                out.flush()
                assert all(str(result[k]) == v for k, v in r.items()), (
                    r,
                    result,
                    layout,
                )


if __name__ == "__main__":
    main()
