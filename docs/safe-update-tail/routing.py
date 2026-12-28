"""Isolate read placement. Both modes build the same two indexes in the same binary."""

import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from control import replicated


def build():
    src = Path("safe_updates.cpp").read_text()
    target = "worker.projected = index.copies[home].get();"
    assert src.count(target) == 1
    src = src.replace(
        target,
        """{
                    const char mode = *std::getenv("PCSM_READ_MODE");
                    worker.projected = index.copies.at(mode == 'L' ? home : size_t(mode - '0')).get();
                }""",
    )
    Path("routing.cpp").write_text(src)


def lane(i):
    for j, q in enumerate(list(replicated())[i::4]):
        for r in range(6):
            modes = ["L", str(((r + 1) // 2 + i + j) % 2)]
            if (r + i + j) % 2:
                modes.reverse()
            for mode in modes:
                log = Path("route") / f"{q.replace('/', '')}-{r}-{mode}.log"
                with log.open("w") as f:
                    subprocess.run(
                        ["./bench", "routing", "az/" + q, "32", "safe_parallel", str(i * 2)],
                        env=dict(os.environ, PCSM_READ_MODE=mode),
                        stdout=f,
                        stderr=subprocess.STDOUT,
                        check=True,
                    )
                print(log, flush=True)


def reduce():
    from summarize import check_log, read, st, total, write

    raw = []
    results = []
    data = {r["path"][3:]: r for r in read("distinct100")}
    for q in replicated():
        records = []
        for r in range(6):
            logs = list(Path("route").glob(f"{q.replace('/', '')}-{r}-*.log"))
            assert len(logs) == 2
            row = dict(query=q, trial=r + 1)
            for log in logs:
                mode = log.stem.split("-")[-1]
                if mode != "L":
                    assert mode in ("0", "1")
                    row["shared_node_index"] = mode
                assert "replica_bytes=3227152" in log.read_text()
                stats = check_log(log, data[q], 32)
                assert stats["domains"] == 2
                for k in ("init", "search", "span_ms", "ms"):
                    row[("local_" if mode == "L" else "shared_") + k] = stats[k]
            records.append(row)
            raw.append(row)
        m = dict(query=q)
        for k in sorted(row):
            if k.startswith(("local_", "shared_")) and k != "shared_node_index":
                m[k] = st.median(x[k] for x in records)
        m["local_wins"] = sum(x["local_search"] < x["shared_search"] for x in records)
        results.append(m)
    assert len(raw) * 2 == len(list(Path("route").glob("*.log")))
    write("routing_trials", [dict(sorted(x.items())) for x in raw])
    write("routing_medians", results)
    print(
        "PASS",
        2 * len(raw),
        "routing runs",
        sum(x["local_wins"] for x in results),
        "local wins in",
        len(raw),
        "pairs",
    )
    for k in ("init", "search", "span_ms", "ms"):
        print(k, "shared vs local", *[round(total(results, s + k), 3) for s in ("shared_", "local_")])


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build()
    elif sys.argv[1] == "measure":
        Path("route").mkdir()
        with ThreadPoolExecutor(max_workers=4) as tp:
            list(tp.map(lane, range(4)))
    elif sys.argv[1] == "reduce":
        reduce()
    else:
        sys.exit("use build, measure or reduce")
