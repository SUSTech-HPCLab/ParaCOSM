"""Independent endpoint counts for vertex-labelled quotient paths.

Read the immutable cache directly. Keep original vertex labels as explicit
unary restrictions. Edge arrays are compacted by the unordered label pair.
The static eliminator never sees incremental messages or replay heads.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "safe-update-rings"))
from oracle import catalog, key, read, write, join, static_count


def pattern(path):
    labels, q = {}, {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        kind, *data = line.split()
        if kind == "v":
            i, label = map(int, data)
            labels[i], q[i] = label, {}
        if kind == "e":
            a, b, t = map(int, data)
            assert a != b and t == 0 and b not in q[a]
            q[a][b] = q[b][a] = tuple(sorted((labels[a], labels[b])))
    return labels, q


def graph(path):
    raw = np.memmap(path, mode="r", dtype=np.uint32)
    _, n, m, width, el, updates = map(int, raw[:6])
    assert el == 1 and width < 65536
    label = raw[6:6+n]
    cursor = n + 6
    view = memoryview(raw)
    length = np.empty(n, np.int32)
    for v in range(n):
        count = view[cursor]
        length[v] = count
        cursor += 3 + 2 * count
    assert cursor + 3 * updates == len(raw) and length.sum() == 2 * m
    start = np.arange(n, dtype=np.int64) * 3 + (n + 9) + length.cumsum() - length
    # Scan in blocks. Keep one orientation, then group by labels once.
    chunks = defaultdict(list)
    edits = raw[cursor:].reshape(-1, 3)
    assert not edits[:, 2].any()

    def add(u, v, change):
        a, b = np.minimum(u, v), np.maximum(u, v)
        assert not (a == b).any()
        la, lb = label[a], label[b]
        code = np.minimum(la, lb) * width + np.maximum(la, lb)
        order = np.argsort(code, kind="stable")
        ids, offsets = np.unique(code[order], return_index=True)
        packed = (a.astype(np.uint64) << 32) | b
        for k, values in zip(ids, np.split(packed[order], offsets[1:])):
            chunks[divmod(int(k), width), change].append(values)

    offset = 0
    for i in range(0, n, 200000):
        count = length[i:i+200000]
        u = np.repeat(np.arange(i, i + len(count), dtype=np.uint32), count)
        pos = start[u] + np.arange(offset, offset + len(u))
        assert not raw[pos + length[u]].any()
        v = raw[pos]
        keep = u < v
        add(u[keep], v[keep], False)
        offset += len(u)
    assert sum(len(a) for g in chunks.values() for a in g) == m
    add(edits[:, 0], edits[:, 1], True)

    def unpack(pairs):
        u, v = (pairs >> 32).astype(np.uint32), pairs.astype(np.uint32)
        return np.concatenate((u, v)), np.concatenate((v, u))

    def arrays(edge):
        base = np.unique(np.concatenate(chunks[edge, False] + [np.zeros(0, np.uint64)]))
        final = np.unique(np.concatenate(chunks[edge, True] + [base]))
        return unpack(base), unpack(final)

    return label, arrays


def run(data, trials, out):
    if trials.is_dir():
        rows = [json.loads(p.read_text()) for p in sorted(trials.glob("*.json"))]
    else:
        rows = read(trials)
    cases = defaultdict(dict)
    for r in rows:
        if (r["status"] == "OK" and r.get("variant", "work") == "work" and r["ds"] != "LS"
                and r["kernel"] in ("quotient", "cyclic_quotient")):
            cases[r["ds"]][key(r)] = r
    checked = []
    for ds, entries in cases.items():
        labels, get = graph(data / "exp" / (ds + ".bin"))
        for k, row in sorted(entries.items()):
            colors, q = pattern(data / catalog[k]["path"])
            allowed = {v: labels == c for v, c in colors.items()}
            edges = {t: get(t) for adj in q.values() for t in adj.values()}
            start, end = (static_count(q, allowed, {e: a[i] for e, a in edges.items()}, join)
                          for i in (0, 1))
            reported = int(row["pos"]) + (int(row["wraps"]) << 64)
            assert not int(row["at_cap"]) and end - start == reported, (k, start, end, reported)
            checked.append(dict(ds=ds, size=k[1], rank=k[2], q=row["q"], kernel=row["kernel"],
                                initial=start, final=end, delta=end-start, reported=reported))
            print("PASS", k, reported, flush=True)
            write(out, checked)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("data", "trials", "out"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
