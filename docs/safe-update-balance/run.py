"""Fresh, same-lane pairs. One lane owns an entire query across all eight configurations."""

import argparse
from collections import defaultdict
import concurrent.futures
from pathlib import Path
import sys
from types import SimpleNamespace

STUDY = Path(__file__).resolve().parent.parent / "safe-update-index"
sys.path.insert(0, str(STUDY))
import matrix  # noqa: E402
from report import key, read  # noqa: E402


def distribute(data, cost_model=False):
    # Static assignment makes restart deterministic. Historical process
    # wall time only balances the four lanes. It never reaches the binary.
    costs = defaultdict(float)
    previous = Path(__file__).with_name("trials.csv") if cost_model else STUDY / "main.csv"
    for r in read(previous):
        if r["algorithm"] in ("tf", "sb") and (not cost_model or r["layout"] == "auto"):
            costs[key(r)] += float(r["wall"])
    rows = [r for r in read(data / "catalog.csv") if r["valid"] in ("ok", "non_simple")]
    assert len(rows) == len(costs) == 1951
    queues = [[] for _ in range(4)]
    loads = [0.0] * 4
    for row in sorted(rows, key=lambda r: (int(r["rank"]), matrix.digest_sort(r["path"]))):
        lane = loads.index(min(loads))
        queues[lane].append(row)
        loads[lane] += costs[key(row)]
    return queues


def main():
    parser = argparse.ArgumentParser()
    for arg in ("data", "before", "after", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--pilot", action="store_true", help="run one case per lane")
    parser.add_argument("--cost", action="store_true", help="compare auto against cost")
    args = parser.parse_args()
    queues = distribute(args.data, args.cost)
    pair = ("auto", "cost") if args.cost else ("byte", "auto")
    layouts = {args.out / name: name for name in pair}
    versions = []
    for folder, exe in zip(layouts, (args.before, args.after)):
        folder.mkdir(parents=True, exist_ok=True)
        versions.append((folder, exe, matrix.digest(exe)))
    matrix.opts = SimpleNamespace(
        data=args.data, resident=False, mode="safe_parallel", limit=0, seconds=6, layouts=layouts
    )

    def lane(i):
        for j, row in enumerate(queues[i]):
            if j and args.pilot:
                break
            parity = i + j
            for a, algo in enumerate(("tf", "sb")[:: (-1) ** (parity % 2)]):
                for b, t in enumerate((16, 32)[:: (-1) ** ((parity // 2 + a) % 2)]):
                    for version in versions[:: (-1) ** ((parity // 4 + a + b) % 2)]:
                        matrix.run(i * 2, row, algo, t, 0, {}, version)
            print("paired", i, j + 1, len(queues[i]), key(row), flush=True)

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))


if __name__ == "__main__":
    main()
