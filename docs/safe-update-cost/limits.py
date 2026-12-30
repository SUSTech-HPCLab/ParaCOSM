"""Diagnose the remaining LSBench inputs independently of the timed binary.

The structural screen uses the final graph and the static checker's
degree-aware masks. It is not an executor trace or a timing prediction.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from math import prod
import multiprocessing
from pathlib import Path

from analyze import catalog, key, read, sample, write
from static import domains, graph, query, static_count, terms


def screen(q, allowed):
    sizes = {a: int(d.sum()) for a, d in allowed.items()}
    fixed = {a for a, n in sizes.items() if n <= 16}
    free = set(q) - fixed
    volume = prod(sizes[a] for a in fixed)
    stats = dict(min_domain=min(sizes.values()), fixed=len(fixed), volume=volume)
    if not min(sizes.values()):
        return "empty", stats
    if not fixed:
        return "no-small-domain", stats
    if volume > 64:
        return "binding-budget", stats
    if any(set(q[a]) & fixed for a in fixed):
        return "adjacent-fixed", stats
    if any((allowed[a] & allowed[b]).any() for a in fixed for b in free):
        return "overlapping-domains", stats
    try:
        for i, _ in enumerate(terms(q, free, allowed), 1):
            if i > 32:
                return "term-budget", stats
    except ValueError as exc:
        if str(exc) != "cyclic term":
            raise
        return "cycle", stats
    return "forest-candidate", stats


def diagnostic(item):
    k, q, reported = item
    allowed = domains(n, final, q)
    reason, stats = screen(q, allowed)
    initial = ending = delta = ""
    if reported is not None:
        initial = static_count(q, allowed, base)
        ending = static_count(q, allowed, final)
        delta = ending - initial
        assert delta >= reported, (k, delta, reported)
    return dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"],
                status="capped" if reported is not None else "timeout",
                screen=reason, **stats, initial=initial, final=ending, delta=delta,
                reported="" if reported is None else reported)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("trials", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    inputs = {}
    for r in read(args.trials):
        k = key(r)
        if k[0] != "LS" or sample(k) != "evaluation" or r["layout"] != "cost" or r["threads"] != "32":
            continue
        if r["status"] == "TIMEOUT":
            reported = None
        elif int(r["at_cap"]):
            reported = int(r["pos"]) + (int(r["wraps"]) << 64)
        else:
            continue
        inputs[k] = k, query(args.data / catalog[k]["path"]), reported
    wanted = {t for _, q, _ in inputs.values() for adj in q.values() for t in adj.values()}
    n, base, final = graph(args.data / "exp/LS.bin", wanted)
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        rows = list(pool.map(diagnostic, inputs.values()))
    write(args.out, rows)
    print(Counter((r["status"], r["screen"]) for r in rows))
