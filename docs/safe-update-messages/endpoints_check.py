"""Compute endpoint differences independently for the formerly censored inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

from run import HERE, read

sys.path.insert(0, str(HERE.parent / "safe-update-blocks"))
import endpoints
from endpoints import oracle, wide


def join(core, weights, edges):
    # A pair of repeated stars can share a wide cover. Intersect the
    # projected tables instead of multiplying the two densest matrices.
    for adj in core.values():
        outside = [j for j in core if j not in adj]
        if (
            len(adj) >= 4
            and sum(len(core[j]) >= 4 for j in outside) >= 2
            and all(set(core[j]) <= set(adj) for j in outside)
        ):
            return wide.count(list(adj), core, weights, edges)
    return endpoints.join(core, weights, edges)


def count(job):
    root, ds, rank = job
    row = oracle.catalog[(ds, 8, rank)]
    q = oracle.query(root / row["path"])
    n, base, final = oracle.graph(
        root / "exp" / (ds + ".bin"), {t for adj in q.values() for t in adj.values()}
    )
    domains = oracle.domains(n, final, q)
    initial, end = (oracle.static_count(q, domains, g, join) for g in (base, final))
    return dict(ds=ds, rank=rank, q=row["q"], initial=initial, final=end, delta=end - initial)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    jobs = sorted(
        {(args.data, r["ds"], int(r["rank"])) for r in read(HERE / "before.csv") if r["status"] == "TIMEOUT"}
    )
    with ProcessPoolExecutor(len(jobs)) as pool:
        oracle.write(args.out, list(pool.map(count, jobs)))
