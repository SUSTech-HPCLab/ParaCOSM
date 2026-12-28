"""Repeat the full three-round baseline with exactly the same lane and trial order."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import sweep


def lane(node):
    items = [row for row in sweep.catalog if int(row["node"]) == node]
    for r in (1, 2, 3):
        for i, row in enumerate(items):
            path = row["path"]
            for t in [16, 32] if (i + r) % 2 == 0 else [32, 16]:
                result = sweep.run((int(row["id"]), path, node), "old", t, r)
                assert result["ok"], result
                for k in ("positive", "negative", "unsafe", "applied"):
                    assert int(sweep.previous[path][k]) == result[k], (path, k, result)
    print("DONE", node, flush=True)


if __name__ == "__main__":
    sweep.root = Path("baseline")
    sweep.root.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as tp:
        list(tp.map(lane, sweep.pool))
