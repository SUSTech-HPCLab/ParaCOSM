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
    p.add_argument("--check-only", action="store_true")
    args = p.parse_args()
    if not args.check_only:
        collect(args)
    result = read(args.output)
    if str(args.control) == "-":
        return
    controls = read(args.control)
    answers = {}
    for r in controls:
        if r["status"] == "OK":
            answers.setdefault(key(r), set()).add((r["sha256"], int(r["final"])))
    assert len(controls) == 120
    assert len(result) == 80
    for r in result:
        r["comparison"] = r["status"]
        if r["status"] == "OK":
            target = answers.get(key(r), set())
            if not target:
                r["comparison"] = "UNVERIFIED"
            elif target != {(r["sha256"], int(r["final"]))}:
                r["comparison"] = "MISMATCH"
    write(args.output, result)
    assert all(r["comparison"] != "MISMATCH" for r in result)


def collect(args):
    catalog = {key(r): r for r in read(args.data / "catalog.csv")}
    active = {
        key(r)
        for r in read(args.data / "eligibility.csv")
        if r["valid"] == "ok" and int(r["expected_applied"])
    }
    first = {}
    for k in catalog:
        if k in active:
            first.setdefault(k[:2], k)
    cases = sorted(first.values())
    assert len(cases) == 20
    jobs = [(k, t, a) for k in cases for t in (16, 32) for a in ("tf", "sb")]

    def run(lane):
        rows = []
        with TemporaryDirectory() as td:
            for k, t, a in jobs[lane::3]:
                r = check(
                    args.exe,
                    args.data,
                    catalog[k],
                    t,
                    a,
                    Path(td) / "trace",
                    mode="batch3",
                    node=2 * (lane + 1),
                )
                print(k, t, a, r["status"], flush=True)
                rows.append(r)
        return rows

    with ThreadPoolExecutor(3) as pool:
        result = [r for batch in pool.map(run, range(3)) for r in batch]
    write(
        args.output,
        result,
        "ds size q rank algorithm threads status applied changed pos final sha256 comparison".split(),
    )


if __name__ == "__main__":
    main()
