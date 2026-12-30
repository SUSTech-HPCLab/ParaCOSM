"""Full-stream fresh-process experiments on disjoint pairs of NUMA nodes."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
from types import SimpleNamespace
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "safe-update-index"))
import matrix
from report import key, read, MANIFEST

PREVIOUS = HERE.parent / "safe-update-cost"
TEAMS = ("16", "32")
ENGINES = ("tf", "sb", "ns", "cg")
catalog = {key(r): r for r in read(MANIFEST / "catalog.csv")}
active = {key(r): int(r["expected_applied"]) for r in read(MANIFEST / "eligibility.csv")
          if r["valid"] == "ok" and int(r["expected_applied"])}


def lanes():
    # Historical wall times only balance the four lanes.
    cost = defaultdict(float)
    for r in read(PREVIOUS / "trials.csv"):
        if r["layout"] == "cost":
            cost[key(r)] += float(r["wall"])
    queues = [[] for _ in range(4)]
    load = [0.] * 4
    for k in sorted(active, key=lambda k: (k[2], matrix.digest_sort(catalog[k]["path"]))):
        i = load.index(min(load))
        queues[i].append(k)
        load[i] += cost[k]
    return queues


def run(data, exe, out, baseline=False, pilot=False, only=None, seconds=6, reps=1, after=None):
    out.mkdir(parents=True, exist_ok=True)
    queues = lanes()
    engines = ENGINES[:2] if baseline else ENGINES
    config = (out, exe, matrix.digest(exe))
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                  seconds=seconds, layouts={out: "cost"})

    def lane(i):
        if after is not None:
            # The reference writes one file at a time per lane. Never
            # execute two measured processes on the same socket pair.
            ds, size, rank = queues[i][-1]
            needed = [after / f"{ds}-{size}-{rank}-{engine}-{t}-0.json"
                      for engine in ENGINES[:2] for t in TEAMS]
            while not all(f.exists() and f.stat().st_size for f in needed):
                time.sleep(5)
            print("ready", i, time.ctime(), flush=True)
        for j, k in enumerate(queues[i]):
            if only is not None and k not in only:
                continue
            if pilot and k[2] >= 10:
                continue
            while (out / f"pause-{i}").exists():
                time.sleep(2)
            for rep in range(reps):
                shift = i + j + rep
                order = engines[shift % len(engines):] + engines[:shift % len(engines)]
                for a, engine in enumerate(order):
                    for t in (16, 32)[::(-1)**((shift // 2 + a) % 2)]:
                        matrix.run(2 * i, catalog[k], engine, t, rep, {}, config)
            print("finished", i, j + 1, len(queues[i]), k, flush=True)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("data", "exe", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--after", type=Path, help="wait for the full reference run on each lane")
    parser.add_argument("--baseline", action="store_true")
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    for name in ("catalog.csv", "eligibility.csv"):
        assert (args.data / name).read_bytes() == (MANIFEST / name).read_bytes()
    run(**vars(args))
