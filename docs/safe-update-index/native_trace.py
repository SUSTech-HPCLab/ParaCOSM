"""Compare native mutable DCS traces with parallel traces on real prefixes."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from check_trace import check
from report import key, read, write


def main():
    p = argparse.ArgumentParser()
    p.add_argument("data", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("control", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    controls = read(args.control)
    catalog = {key(r): r for r in read(args.data / "catalog.csv")}
    answers = {}
    for r in controls:
        if r["status"] == "OK":
            answers.setdefault(key(r), set()).add((r["sha256"], int(r["final"])))
    assert len(controls) == 120
    cases = sorted({key(r) for r in controls})
    assert len(cases) == 20
    jobs = [(k, t, a) for k in cases for t in (16, 32) for a in ("tf", "sb")]

    def run(lane):
        rows = []
        with TemporaryDirectory() as td:
            for k, t, a in jobs[lane::4]:
                r = check(
                    args.exe,
                    args.data,
                    catalog[k],
                    t,
                    a,
                    Path(td) / "trace",
                    mode="batch3",
                    node=2 * lane,
                )
                r["comparison"] = r["status"]
                if r["status"] == "OK":
                    target = answers.get(k, set())
                    if not target:
                        r["comparison"] = "UNVERIFIED"
                    elif target != {(r["sha256"], int(r["final"]))}:
                        r["comparison"] = "MISMATCH"
                print(k, t, a, r["comparison"], flush=True)
                rows.append(r)
        return rows

    with ThreadPoolExecutor(4) as pool:
        result = [r for batch in pool.map(run, range(4)) for r in batch]
    write(
        args.output,
        result,
        "ds size q rank algorithm threads status applied changed pos final sha256 comparison".split(),
    )
    assert all(r["comparison"] != "MISMATCH" for r in result)


if __name__ == "__main__":
    main()
