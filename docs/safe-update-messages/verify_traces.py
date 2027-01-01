"""Compare full per-update traces at two thread counts, including physical graph checks."""

import argparse
import hashlib
import os
import re
import subprocess
from tempfile import TemporaryDirectory

from audit import save, key
from run import HERE, MANIFEST, LIMIT, Path, digest, read


def check(exe, data, row, t, cpus, trace):
    q = data / row["path"]
    assert digest(q) == row["sha256"]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "PCSM_"))}
    env.update(
        PCSM_SAFE_DCS="cost",
        PCSM_SAFE_TRACE=str(trace),
        PCSM_SAFE_VERIFY="1",
        OMP_NUM_THREADS=str(t),
        OMP_PROC_BIND="true",
        OMP_DYNAMIC="false",
        GOMP_CPU_AFFINITY=" ".join(cpus),
    )
    cmd = [
        "taskset",
        "-c",
        ",".join(cpus),
        exe.resolve(),
        data / "exp" / (row["ds"] + ".bin"),
        q,
        str(t),
        "0",
        str(LIMIT),
        "safe_parallel",
        "tf",
    ]
    out = subprocess.check_output(cmd, env=env, text=True, timeout=LIMIT + 120)
    info = dict(re.findall(r"(\w+)=(\S+)", out))
    assert "DONE " in out and f"Verified graph edges={info['final']}" in out
    h = hashlib.sha256()
    last = -1
    prev = changes = n = 0
    with trace.open() as f:
        for line in f:
            j, total, negative = map(int, line.split())
            assert last < j < int(info["input"]) and negative == 0 and total >= prev
            h.update((total - prev).to_bytes(16, "little"))
            changes += total != prev
            last, prev = j, total
            n += 1
    assert int(info["applied"]) == n and int(info["pos"]) == prev and changes == int(info["changed"])
    return dict(
        ds=row["ds"],
        rank=row["rank"],
        q=row["q"],
        threads=t,
        kernel=info["algorithm"],
        applied=n,
        changed=changes,
        pos=prev,
        raw_sha256=h.hexdigest(),
        trace_sha256=digest(trace),
        binary=digest(exe),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for f in ("exe", "data", "out"):
        p.add_argument(f, type=Path)
    p.add_argument("--cpus", required=True)
    args = p.parse_args()
    cpus = args.cpus.split(",")
    assert len(set(cpus)) == len(cpus) == 32
    before = read(HERE / "before.csv")
    wanted = {key(r) for r in before if r["status"] == "TIMEOUT" or int(r["wraps"] or 0)}
    prior = {
        (key(r), int(r["threads"])): r
        for r in read(HERE.parent / "safe-update-blocks/uncapped.csv")
        if r["size"] == "8"
    }
    results = []
    with TemporaryDirectory() as tmp:
        for row in read(MANIFEST / "catalog.csv"):
            if row["size"] != "8" or key(row) not in wanted:
                continue
            for t in (16, 32):
                r = check(args.exe, args.data, row, t, cpus[:t], Path(tmp) / "trace")
                old = prior.get((key(row), t))
                if old:
                    assert old["raw_sha256"] == r["raw_sha256"] and int(old["full"]) == r["pos"]
                if t == 32:
                    assert r["trace_sha256"] == results[-1]["trace_sha256"]
                print(row["q"], t, r["pos"], flush=True)
                results.append(r)
                save(args.out, results)
    assert len(results) == len(wanted) * 2
