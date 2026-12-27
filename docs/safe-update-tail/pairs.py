"""Additional paired runs, separate from both the sweep and the ablation."""

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
from control import focus


def lane(q):
    entry = next(x for x in csv.DictReader(open("catalog.csv")) if x["path"] == "az/" + q)
    for i in range(8):
        for t in [16, 32] if i % 2 else [32, 16]:
            for exe in ["new", "old"] if (i // 2 + t // 16) % 2 else ["old", "new"]:
                log = Path("paired") / f"{q.replace('/', '')}-{t}-{i}-{exe}.log"
                with log.open("w") as f:
                    subprocess.run(
                        ["./bench", exe, entry["path"], str(t), "safe_parallel", str(2 * focus.index(q))],
                        stdout=f,
                        stderr=subprocess.STDOUT,
                        check=True,
                    )
                print(log, flush=True)


def reduce():
    from summarize import read, write, check_log, st

    data = {r["path"][3:]: r for r in read("distinct100")}
    raw = []
    results = []
    for q in focus:
        for t in (16, 32):
            rows = []
            for i in range(8):
                row = dict(query=q, threads=t, trial=i + 1)
                for exe in ["old", "new"]:
                    log = Path("paired") / f"{q.replace('/', '')}-{t}-{i}-{exe}.log"
                    v = check_log(log, data[q], t)
                    assert v["domains"] == t // 16
                    row.update({exe + "_" + k: v[k] for k in ("init", "search", "span_ms", "ms")})
                raw.append(row)
                rows.append(row)
            result = dict(query=q, threads=t)
            for k in ("init", "search", "span_ms", "ms"):
                for exe in ("new_", "old_"):
                    result[exe + k] = st.median(x[exe + k] for x in rows)
                result[k + "_wins"] = sum(x["new_" + k] < x["old_" + k] for x in rows)
                result[k + "_paired_change_pct"] = 100 * st.median(
                    x["new_" + k] / x["old_" + k] - 1 for x in rows
                )
            print(
                q,
                t,
                round(result["old_search"], 2),
                round(result["new_search"], 2),
                result["search_wins"],
                round(result["search_paired_change_pct"], 2),
            )
            results.append(result)
    assert len(raw) * 2 == len(list(Path("paired").glob("*.log"))) == 128
    write("paired_trials", raw)
    write("paired_medians", results)


if __name__ == "__main__":
    if sys.argv[1] == "measure":
        Path("paired").mkdir()
        with ThreadPoolExecutor(max_workers=4) as tp:
            list(tp.map(lane, focus))
    elif sys.argv[1] == "reduce":
        reduce()
    else:
        sys.exit("use measure or reduce")
