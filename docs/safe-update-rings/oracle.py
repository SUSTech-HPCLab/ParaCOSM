"""Check LS counts by independent static weighted joins on the two endpoint graphs.

No Safe Update code, snapshot data, candidate columns, or directed anchor
orders. The historical leaf eliminator calls into SciPy for residual cores.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import multiprocessing
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix

from sweep import PREVIOUS, catalog, key, read

sys.path.insert(0, str(PREVIOUS))
from static import MAX, domains, graph, multiply, query, static_count, write


def checked(*factors):
    bound = 1
    for factor in factors:
        bound *= int(factor)
    if bound > MAX:
        raise OverflowError(bound)


def join(core, weights, edges):
    """Minimize the actual two-edge path count at each elimination.

    Keep sparse products in uint64 only when the entire accumulation
    fits. Terminal dot products use Python integers.
    """
    ids, local = {}, {}
    if any(not a.any() for a in weights.values()):
        return 0
    for a, w in weights.items():
        ids[a] = np.full(w.size, -1, dtype=np.int32)
        local[a] = w[w != 0]
        ids[a][w != 0] = np.arange(len(local[a]))
    rows = {a: {} for a in core}
    for a in core:
        for b, t in core[a].items():
            if b in rows[a]:
                continue
            x, y, _ = edges[t]
            u, v = ids[a][x], ids[b][y]
            ok = (u >= 0) & (v >= 0)
            if not ok.any():
                return 0
            m = csr_matrix((np.ones(ok.sum(), np.uint64), (u[ok], v[ok])),
                           shape=(len(local[a]), len(local[b])))
            rows[a][b] = m
            rows[b][a] = m.T.tocsr()

    def cost(a):
        if len(rows[a]) < 2:
            return -1
        if len(rows[a]) > 2:
            return sys.maxsize
        x, y = rows[a].values()
        return int(np.diff(x.indptr).astype(np.uint64) @ np.diff(y.indptr).astype(np.uint64))

    factor = 1
    while rows:
        i = min(rows, key=cost)
        adj = rows.pop(i)
        w = local[i]
        for a in adj:
            del rows[a][i]
        if not adj:
            factor *= sum(map(int, w))
        elif len(adj) == 1:
            a, = adj
            m = adj[a].tocoo()
            # This also handles the final edge without summing large
            # products inside a uint64 sparse matrix.
            values = multiply(w[m.row], m.data)
            if not rows[a]:
                factor *= sum(map(int, multiply(values, local[a][m.col])))
                del rows[a]
            else:
                if int(values.max()) * int(np.bincount(m.col).max()) > MAX:
                    values = values.astype(object)
                total = np.zeros(len(local[a]), dtype=values.dtype)
                np.add.at(total, m.col, values)
                local[a] = multiply(local[a], total)
        else:
            assert len(adj) == 2
            a, b = adj
            x, y = adj.values()
            checked(x.data.max(), y.data.max(), w.max(), min(len(w), x.nnz, y.nnz))
            m = x.T.tocsr() @ y.multiply(w.astype(np.uint64)[:, None])
            if not m.nnz:
                return 0
            if a in rows[b]:
                if len(rows[a]) == len(rows[b]) == 1:
                    # Closing the component. The two sparse factors can
                    # individually fit uint64 while their pointwise product
                    # cannot. Align their support, then widen before the
                    # first multiplication and accumulate in Python ints.
                    coords = m.tocoo()
                    u, v = coords.row, coords.col
                    other = np.asarray(rows[a][b][u, v]).reshape(-1)
                    values = multiply(coords.data, other)
                    values = multiply(values, local[a][u])
                    factor *= sum(map(int, multiply(values, local[b][v])))
                    del rows[a], rows[b]
                    continue
                checked(m.data.max(), rows[a][b].data.max())
                m = m.multiply(rows[a][b])
                if not m.nnz:
                    return 0
            rows[a][b] = m.tocsr()
            rows[b][a] = m.T.tocsr()
    return factor


def verify(item):
    k, q, r = item
    allowed = domains(n, final, q)
    start = static_count(q, allowed, base, join)
    end = static_count(q, allowed, final, join)
    reported = int(r["pos"]) + (int(r["wraps"]) << 64)
    if int(r["at_cap"]):
        assert end - start >= reported
    else:
        assert end - start == reported, (k, end, start, reported)
    return dict(ds=k[0], size=k[1], rank=k[2], q=r["q"], kernel=r["kernel"], initial=start,
                final=end, delta=end - start, reported=reported, at_cap=r["at_cap"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--resume", action="store_true", help="reuse checked rows on the same data")
    args = parser.parse_args()
    if args.results.is_dir():
        trials = (json.loads(p.read_text()) for p in sorted(args.results.glob("LS-*.json")))
    else:
        trials = read(args.results)
    cases = {}
    for r in trials:
        if (r["ds"] != "LS" or r["status"] != "OK" or r.get("variant") == "ref"
                or r["kernel"] not in ("cyclic_quotient", "quotient", "separator")):
            continue
        if not args.all and r["kernel"] != "cyclic_quotient":
            continue
        k = key(r)
        cases[k] = (k, query(args.data / catalog[k]["path"]), r)
    entries = []
    if args.resume and args.out.exists():
        entries = read(args.out)
        for done in entries:
            k, _, r = cases.pop(key(done))
            assert (done["q"], done["kernel"]) == (r["q"], r["kernel"])
            assert int(done["reported"]) == int(r["pos"]) + (int(r["wraps"]) << 64)
            assert int(done["at_cap"]) == int(r["at_cap"])
            assert int(done["delta"]) == int(done["final"]) - int(done["initial"])
            if int(r["at_cap"]):
                assert int(done["delta"]) >= int(done["reported"])
            else:
                assert done["delta"] == done["reported"]
    print("Checked", len(entries), "pending", len(cases), flush=True)
    if not cases:
        sys.exit()
    wanted = {t for _, q, _ in cases.values() for adj in q.values() for t in adj.values()}
    n, base, final = graph(args.data / "exp/LS.bin", wanted)
    failures = []
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        jobs = {pool.submit(verify, item): item[0] for item in sorted(cases.values())}
        for job in as_completed(jobs):
            if job.exception():
                print("FAIL", jobs[job], job.exception().__cause__, flush=True)
                failures.append(jobs[job])
                continue
            r = job.result()
            entries.append(r)
            print("PASS", r, flush=True)
            tmp = args.out.with_suffix(".tmp")
            write(tmp, sorted(entries, key=key))
            tmp.replace(args.out)
    if failures:
        sys.exit(f"Failed {failures}")
