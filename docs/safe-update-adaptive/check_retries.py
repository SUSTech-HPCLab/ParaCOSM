"""Exercise the two previously failing replay streams, including forced retries."""

import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from adapt_stats import read, save, catalog, key


def pair(bins, tset, reps, root):
    cpu = [node * 48 + 32 + 2 * j for node in range(4) for j in range(8)]
    rows = list(read("azfirst.csv"))
    seen = {key(r): r["pos"] for r in rows if r["binary"] == "candidatef"}
    bad = sorted({key(r) for r in rows if r["pos"] != seen[key(r)]})
    assert len(bad) == 2
    retries = dict.fromkeys(bins, 0)
    for k in bad:
        for t in tset:
            cpus = ",".join(map(str, cpu[:t]))
            for rep in range(reps):
                for b in bins:
                    trace = root / "trace"
                    trace.unlink(missing_ok=True)
                    cmd = [
                        "taskset",
                        "-c",
                        cpus,
                        "./" + b,
                        "exp/" + k[0] + ".bin",
                        catalog[k]["path"],
                        str(t),
                        "0",
                        "60",
                        "safe_parallel",
                    ]
                    env = dict(
                        os.environ,
                        PCSM_SAFE_TRACE=str(trace),
                        PCSM_SAFE_VERIFY="1",
                        OMP_PROC_BIND="true",
                        OMP_DYNAMIC="FALSE",
                        OMP_NUM_THREADS=str(t),
                        GOMP_CPU_AFFINITY=cpus.replace(",", " "),
                    )
                    log = subprocess.check_output(cmd, env=env, text=True, timeout=80)
                    info = dict(re.findall(r"(\w+)=(\d+)", log))
                    raw = trace.read_bytes()
                    digest = hashlib.sha256(raw).hexdigest()
                    if b == bins[0]:
                        reference = raw
                    row = dict(
                        ds=k[0],
                        size=k[1],
                        rank=k[2],
                        q=catalog[k]["q"],
                        t=t,
                        rep=rep,
                        binary=b,
                        events=raw.count(b"\n"),
                        positive=info["pos"],
                        fallback=info.get("fallbacks", 0),
                        same=int(raw == reference),
                        sha256=digest,
                    )
                    print(row, flush=True)
                    assert (
                        row["same"] and info["pos"] == seen[k] and row["events"] == int(info["applied"])
                    ), row
                    retries[b] += int(row["fallback"])
                    yield row
    assert retries["stressf"] > 0


if __name__ == "__main__":
    with TemporaryDirectory(dir="exp") as d:
        save(sys.argv[1], pair(["goldf", "switchf", "stressf"], [16, 32], 3, Path(d)))
