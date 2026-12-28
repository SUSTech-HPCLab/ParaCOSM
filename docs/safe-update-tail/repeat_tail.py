"""Repeat tail measurements with exactly the same instruments on both sides."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import statistics as st
import subprocess
import sys
from control import focus


def lane(q):
    for i in range(8):
        exes = ["diag_base", "diag_safe_updates"]
        for exe in exes[:: (-1 if i % 2 else 1)]:
            log = Path("repeat") / f"{q.replace('/', '')}-{i}-{exe}.log"
            with log.open("w") as f:
                subprocess.run(
                    ["./bench", exe, "az/" + q, "32", "safe_parallel", str(2 * focus.index(q))],
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
            print(log, flush=True)


def reduce():
    from summarize import read, write, check_log

    data = {r["path"][3:]: r for r in read("distinct100")}
    threads = []
    runs = []
    summary = []
    for q in focus:
        rows = []
        for i in range(8):
            r = dict(query=q, trial=i + 1)
            for tag, exe in [("old", "diag_base"), ("new", "diag_safe_updates")]:
                log = Path("repeat") / f"{q.replace('/', '')}-{i}-{exe}.log"
                stats = check_log(log, data[q], 32)
                fins = {}
                for line in log.read_text().splitlines():
                    if line.startswith("FIN "):
                        _, tid, finish, jobs, loads = line.split()
                        fins[int(tid)] = float(finish)
                        threads.append(
                            dict(
                                query=q,
                                trial=i + 1,
                                exe=tag,
                                thread=tid,
                                finish=finish,
                                jobs=jobs,
                                head_loads=loads,
                            )
                        )
                assert set(fins) == set(range(32))
                assert abs(max(fins.values()) - stats["search"]) < 0.01
                mid = st.median(fins.values())
                r[tag + "_median"] = mid
                r[tag + "_last"] = max(fins.values())
                r[tag + "_gap"] = r[tag + "_last"] - mid
                r[tag + "_shared"] = stats["shared"]
            rows.append(r)
            runs.append(r)
        result = dict(query=q, wins=sum(x["old_gap"] > x["new_gap"] for x in rows))
        for k in rows[0]:
            if k.startswith(("old_", "new_")):
                result[k] = st.median(x[k] for x in rows)
        summary.append(result)
        print(q, round(result["old_gap"], 2), round(result["new_gap"], 2), result["wins"])
    assert len(threads) == 2048 and len(runs) == 32
    write("repeat_workers", threads)
    write("repeat_trials", runs)
    write("repeat_medians", summary)


if __name__ == "__main__":
    if sys.argv[1] == "measure":
        Path("repeat").mkdir()
        with ThreadPoolExecutor(max_workers=4) as tp:
            list(tp.map(lane, focus))
    elif sys.argv[1] == "reduce":
        reduce()
    else:
        sys.exit("use measure or reduce")
