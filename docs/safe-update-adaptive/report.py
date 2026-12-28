"""Rebuild paired results, timer breakdowns and the offline view from trial CSVs."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--cross", type=Path, default=here.parent / "safe-update-cross")
parser.add_argument("--data", type=Path, default=here)
parser.add_argument("--out", type=Path, default=here)
args = parser.parse_args()
cross = args.cross.resolve()
data = args.data.resolve()
out = args.out.resolve()
out.mkdir(exist_ok=True, parents=True)
sys.path.insert(0, str(cross))
sys.path.insert(0, str(here))
os.chdir(cross)
import adapt_stats as a
import matrix
import summarize as s
import uncertainty as u
import regressions as reg


def export(raw, name, hi, lo=0, reps=1, cap=6):
    records = list(s.read(data / raw))
    target = {k: reps for k, v in s.cat.items() if v["valid"] != "disconnected" and lo <= k[2] < hi}
    matrix.verify(data / raw, target, cap)
    a.load_all(data / raw, answers)
    for r in records:
        identity = (s.key(r), r["binary"], r["t"])
        assert hashes.setdefault(r["binary"], r["exe"]) == r["exe"]
        if name == "":
            first[identity] = r.copy()
        elif name == "repeat_" and r["rep"] == "0":
            assert first[identity] == r
        # The prior report module expects these names for old and new.
        # Only change in-memory aliases, retaining the recorded hashes.
        r["binary"] = {"goldf": "reff", "switchf": "candidatef"}[r["binary"]]
    if not name:
        s.save("trials.csv", records)
    pairs = list(s.collapse(records, range(reps), cap))
    s.save(name + "pairs.csv", pairs)
    result = list(s.subsets(pairs))
    s.save(name + "summary.csv", result)
    for r in result:
        if r["size"] == "all" and r["group"] in ("test", "pilot" if hi == 10 else "test_active"):
            if r["group"] == "test_active" and r["ds"] != "LS":
                continue
            print(
                name or "main",
                r["ds"],
                r["group"],
                r["n"],
                *[r[k + "_complete"] for k in s.columns],
                *(
                    round(r.get(t + "_ratio", 0), 3)
                    for t in ["speed16", "speed32", "scale_old", "scale_new"]
                ),
            )


def render(script, *params):
    subprocess.run([sys.executable, str(cross / script), *params], check=True)


answers = {}
first = {}
hashes = {}
with TemporaryDirectory() as tmp:
    os.chdir(tmp)
    for file in ["catalog.csv", "eligibility.csv", "classes.csv", "audit.csv"]:
        os.symlink(cross / file, file)
    hi = 1 + max(int(r["rank"]) for r in s.read(data / "main.csv"))
    export("main.csv", "", hi)
    if hi == 100:
        if (data / "rep.csv").exists():
            export("rep.csv", "repeat_", 30, 10, 3)
        if (data / "rtlong.csv").exists():
            export("rtlong.csv", "long_", 12, 10, 1, 60)
        reg.report("")
        flags = Path("repeat_regressions.csv")
        if flags.exists() and not flags.read_text().strip():
            header = Path("regressions.csv").read_text().splitlines()[0]
            flags.write_text(header.removesuffix(",repeat_flag") + "\n")
        s.save("intervals.csv", u.intervals(list(s.read("pairs.csv"))))
        render("tables.py")
        render("dashboard.py")
        commit = (data / "engine.txt").read_text().strip()[:7]
        for name in ["TABLES.md", "Cross.html", "overview.svg"]:
            p = Path(name)
            p.write_text(p.read_text().replace("0bbce27", "b1da6c8").replace("bd38f98", commit))
        if shutil.which("node"):
            render("check-view.py", "Cross.html")
    for f in Path(".").iterdir():
        if f.is_file() and not f.is_symlink() and f.name != "trials.csv":
            shutil.copyfile(f, out / f.name)
    os.chdir(cross)

if data != out:
    shutil.copyfile(data / "engine.txt", out / "engine.txt")
for module in ["diagnostics.py", "follow_report.py"]:
    if module == "follow_report.py" and not (data / "rtadverse.csv").is_file():
        continue
    subprocess.run(
        [sys.executable, str(here / module), "--cross", str(cross), "--data", str(data), "--out", str(out)],
        check=True,
    )
subprocess.run([sys.executable, str(here / "scaling_view.py"), str(out)], check=True)
