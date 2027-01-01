"""Compare the full incremental trace with static joins at interior prefixes."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from audit import key, save
from verify_traces import check
from endpoints_check import oracle, join
from run import HERE, MANIFEST, read


def verify(args, row, trace, reference):
    sys_id = key(row)
    actual = check(args.exe, args.data, row, 16, args.cpus.split(",")[:16], trace)
    for name in ("trace_sha256", "binary", "raw_sha256"):
        assert actual[name] == reference[name]
    path = args.data / "exp" / (row["ds"] + ".bin")
    q = oracle.query(args.data / row["path"])
    n, base, final = oracle.graph(path, {t for adj in q.values() for t in adj.values()})
    # The final domains are a superset for every earlier prefix.
    domains = oracle.domains(n, final, q)
    raw = np.memmap(path, mode="r", dtype=np.uint32)
    size = int(raw[5])
    stream = raw[-3 * size :].reshape(-1, 3)
    initial = oracle.static_count(q, domains, base, join)
    last = 0
    with trace.open() as src:
        events = (tuple(map(int, line.split())) for line in src)
        record = next(events, None)
        for j in range(1, 4):
            count = size * j // 4
            while record and record[0] < count:
                last = record[1]
                record = next(events, None)
            prefix = {}
            for t, (u, v) in base.items():
                x, y = stream[:count][stream[:count, 2] == t, :2].T
                prefix[t] = np.concatenate((u, x, y)), np.concatenate((v, y, x))
            total = oracle.static_count(q, domains, prefix, join)
            assert total - initial == last, (sys_id, count, total, initial, last)
            print(row["q"], count, last, flush=True)
            yield dict(
                ds=row["ds"],
                rank=row["rank"],
                q=row["q"],
                prefix=count,
                initial=initial,
                static=total,
                incremental=last,
                trace_sha256=actual["trace_sha256"],
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for f in ("exe", "data", "out"):
        parser.add_argument(f, type=Path)
    parser.add_argument("--cpus", required=True)
    args = parser.parse_args()
    assert len(set(args.cpus.split(","))) >= 16
    wanted = {key(r) for r in read(HERE / "before.csv") if r["status"] == "TIMEOUT"}
    traces = {key(r): r for r in read(args.out / "traces.csv") if r["threads"] == "16"}
    output = []
    with TemporaryDirectory() as tmp:
        for row in read(MANIFEST / "catalog.csv"):
            if row["size"] == "8" and key(row) in wanted:
                output.extend(verify(args, row, Path(tmp) / "trace", traces[key(row)]))
                save(args.out / "prefixes.csv", output)
    assert len(output) == 3 * len(wanted)
