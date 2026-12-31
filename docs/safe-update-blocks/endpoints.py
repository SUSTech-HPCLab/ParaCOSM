"""Independent endpoint verification of the quotient and separator answers."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
import json
import multiprocessing
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "safe-update-rings"))
import oracle
import wide
from oracle import catalog, key, read, write

sparse_join = oracle.join


def width_two(core):
    links = {a: set(edges) for a, edges in core.items()}
    while links:
        a = min(links, key=lambda i: len(links[i]))
        nbrs = links.pop(a)
        if len(nbrs) > 2:
            return False
        for b in nbrs:
            links[b] = (links[b] | nbrs) - {a, b}
    return True


def join(core, weights, edges):
    """For a wider term, certify an equality on the actual endpoint graph.

    Compare both extreme neighbor ids of every possible pivot. If they
    coincide, the two incident constraints must have the same endpoint.
    No streaming columns, plans, thresholds or counters are used.
    """
    narrow = width_two(core)
    axes = wide.cover(core, weights)
    if axes and (not narrow or (len(core) >= 5 and
                 min(np.count_nonzero(weights[i]) for i in core if i not in axes) >
                 max(np.count_nonzero(weights[i]) for i in axes))):
        return wide.count(axes, core, weights, edges)
    if len(core) >= 7:
        small = wide.pendant(core, weights, edges)
        if small is not None:
            return join(*small, edges) if small[0] else 0
    if narrow:
        try:
            return sparse_join(core, weights, edges)
        except MemoryError as exc:
            raise MemoryError(str(core)) from exc
    for i, adj in core.items():
        for a, b in combinations(adj, 2):
            if adj[a] != adj[b]:
                continue
            x, y, _ = edges[adj[a]]
            keep = (weights[i][x] != 0) & ((weights[a][y] != 0) | (weights[b][y] != 0))
            if not keep.any():
                return 0
            u, v = x[keep], y[keep]
            low = np.full(len(weights[i]), len(weights[i]), dtype=np.int64)
            high = np.full_like(low, -1)
            np.minimum.at(low, u, v)
            np.maximum.at(high, u, v)
            if np.any(low < high):
                continue
            reduced = {j: {} for j in core if j != b}
            for j, links in core.items():
                for k, t in links.items():
                    src, dst = (a if j == b else j), (a if k == b else k)
                    if src == dst or reduced[src].setdefault(dst, t) != t:
                        return 0
            w = dict(weights)
            w[a] = oracle.multiply(w[a], w.pop(b))
            return join(reduced, w, edges)
    raise ValueError(f"unsupported width for {core}")


def verify(data, results, out, workers, resume):
    if results.is_dir():
        trials = (json.loads(p.read_text()) for p in sorted(results.glob("LS-*.json"))
                  if p.stat().st_size)
    else:
        trials = read(results)
    todo = {}
    for r in trials:
        if (r["ds"] != "LS" or r["status"] != "OK" or r.get("variant") == "ref"
                or r["kernel"] not in ("cyclic_quotient", "quotient", "separator")):
            continue
        k = key(r)
        todo[k] = (k, oracle.query(data / catalog[k]["path"]), r)
    done = read(out) if resume and out.exists() else []
    for prev in done:
        k, _, r = todo.pop(key(prev))
        assert prev["q"] == r["q"] and prev["kernel"] == r["kernel"]
        assert int(prev["at_cap"]) == int(r["at_cap"])
        assert int(prev["reported"]) == int(r["pos"]) + (int(r["wraps"]) << 64)
        delta = int(prev["final"]) - int(prev["initial"])
        assert delta == int(prev["delta"])
        if int(r["at_cap"]):
            assert delta >= int(prev["reported"])
        else:
            assert delta == int(prev["reported"])
    print("verified", len(done), "pending", len(todo), flush=True)
    if not todo:
        return
    wanted = {t for _, q, _ in todo.values() for adj in q.values() for t in adj.values()}
    oracle.n, oracle.base, oracle.final = oracle.graph(data / "exp/LS.bin", wanted)
    oracle.join = join
    errors = []
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
        jobs = {pool.submit(oracle.verify, item): item[0] for item in sorted(todo.values())}
        for job in as_completed(jobs):
            if job.exception():
                print("FAIL", jobs[job], job.exception().__cause__, flush=True)
                errors.append(jobs[job])
                continue
            answer = job.result()
            done.append(answer)
            tmp = out.with_suffix(".tmp")
            write(tmp, sorted(done, key=key))
            tmp.replace(out)
            print("PASS", jobs[job], answer["delta"], flush=True)
    if errors:
        raise SystemExit(f"unverified {errors}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("data", "results", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    verify(**vars(parser.parse_args()))
