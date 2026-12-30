"""Replay 4096 physical updates in each cell with trace and graph verification on."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

from results import catalog, key, read, write, STUDY
from check_trace import check


def main():
    parser = argparse.ArgumentParser()
    for arg in ("data", "exe", "dest"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--unresolved", type=Path, help="complete ring trace results")
    parser.add_argument("--before", type=Path)
    parser.add_argument("--limits", nargs="+", type=int, default=(4096, 65536, 262144, 1048576))
    parser.add_argument("--seconds", type=int, default=90)
    parser.add_argument("--layout", choices=("auto", "cost"), default="auto")
    args = parser.parse_args()
    if args.unresolved:
        records = []
        with TemporaryDirectory() as tmp:
            for r in read(args.unresolved):
                if "TIMEOUT" not in (r["byte"], r["auto"]):
                    continue
                for limit in args.limits:
                    pair = []
                    for layout, exe in [("byte", args.before), ("auto", args.exe)]:
                        row = check(
                            exe,
                            args.data,
                            catalog[key(r)],
                            32,
                            "sb",
                            Path(tmp) / "trace",
                            node=4,
                            layout=layout,
                            verify=True,
                            limit=limit,
                            seconds=args.seconds,
                        )
                        pair.append(row)
                        records.append(dict(row, limit=limit, layout=layout))
                        print(records[-1], flush=True)
                    write(
                        args.dest,
                        records,
                        "ds size rank q algorithm threads layout limit status applied changed pos final sha256".split(),
                    )
                    if any(row["status"] == "TIMEOUT" for row in pair):
                        break
                    assert pair[0] == pair[1]
        return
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
                layout=args.layout,
                verify=True,
            )
            assert {k: str(v) for k, v in r.items()} == row, (r, row)
            writer.writerow(r)
            out.flush()
            print(key(row), row["threads"], row["algorithm"], "PASS", flush=True)


if __name__ == "__main__":
    main()
