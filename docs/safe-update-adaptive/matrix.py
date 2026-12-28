"""Launch frozen full-stream trials. Preserve CPU lanes for the two extra repetitions."""

from pathlib import Path
from datetime import datetime, timezone
from adapt_stats import load_all, catalog
import csv
import subprocess as sp
import sys


def export(name, output):
    tmp = Path(output + ".part")
    with tmp.open("w") as f:
        sp.run([sys.executable, "adapt_export.py", name], stdout=f, check=True)
    return tmp


def run(name, ds, lo, hi, cap, reps):
    print(datetime.now(timezone.utc), name, ds, lo, hi, cap, reps, flush=True)
    with open("exp/" + name + ".log", "a") as log:
        sp.run(
            [
                sys.executable,
                "screen.py",
                name,
                "goldf,switchf",
                ds,
                f"{lo}:{hi}",
                "16,32",
                str(cap),
                "0",
                str(reps),
            ],
            check=True,
            stdout=log,
        )


def verify(tmp, expected, cap=6):
    groups = load_all(tmp)
    assert set(groups) == {(b, t) for b in ("goldf", "switchf") for t in (16, 32)}
    slots = {}
    for records in groups.values():
        assert expected.keys() == records.keys()
        for k, n in expected.items():
            assert records[k].keys() == {str(i) for i in range(n)}
            for r in records[k].values():
                assert slots.setdefault(k, r["node"]) == r["node"] and int(r["cap"]) == cap
    print("validated", len(expected), "files", sum(expected.values()) * 4, "trials", flush=True)


if __name__ == "__main__":
    sets = "AZ,LJ,LS,OK"
    ranges = [(0, 10), (10, 30), (30, 50), (50, 70), (70, 90), (90, 100)]
    target = {k: 1 for k, v in catalog.items() if v["valid"] != "disconnected"}
    assert len(target) == 1951
    action = sys.argv[1]
    if action == "main":
        for lo, hi in ranges:
            run("rtmain", sets, lo, hi, 6, 1)
            tmp = export("rtmain", "main.csv")
            # A resumed job can already contain results for later tranches.
            with tmp.open() as f:
                rows = [r for r in csv.DictReader(f) if int(r["rank"]) < hi and int(r["rep"]) == 0]
            with tmp.open("w") as f:
                out = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
                out.writeheader()
                out.writerows(rows)
            verify(tmp, {k: 1 for k in target if k[2] < hi})
            tmp.replace("main.csv")
    elif action == "rep":
        run("rtmain", sets, 10, 30, 6, 3)
        tmp = export("rtmain", "combined.csv")
        verify(tmp, {k: (3 if 10 <= k[2] < 30 else 1) for k in target})
        with tmp.open() as f:
            data = [r for r in csv.DictReader(f) if 10 <= int(r["rank"]) < 30]
        with open("rep.csv", "w") as f:
            out = csv.DictWriter(f, fieldnames=data[0].keys(), lineterminator="\n")
            out.writeheader()
            out.writerows(data)
    elif action == "long":
        run("rtlong", sets, 10, 12, 60, 1)
        tmp = export("rtlong", "rtlong.csv")
        verify(tmp, {k: 1 for k in target if 10 <= k[2] < 12}, 60)
        tmp.replace("rtlong.csv")
    else:
        raise ValueError(action)
    print(datetime.now(timezone.utc), "done", action, flush=True)
