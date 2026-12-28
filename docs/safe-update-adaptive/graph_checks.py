"""Compare ordinary search with independent writeback verification enabled."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from adapt_stats import catalog, applied, audit, save


def compare(arg):
    i, k = arg
    t = 32
    cpus = ",".join(
        str(x) for node in range(4 * i, 4 * i + 4) for x in range(node * 48 + 32, node * 48 + 48, 2)
    )
    ds, size, rank = k
    env = dict(
        os.environ,
        OMP_NUM_THREADS=str(t),
        OMP_DYNAMIC="FALSE",
        OMP_PROC_BIND="true",
        GOMP_CPU_AFFINITY=cpus.replace(",", " "),
    )
    rows = []
    with TemporaryDirectory(dir="exp") as tmp:
        path = Path(tmp) / "trace"
        env["PCSM_SAFE_TRACE"] = str(path)
        for b in ["goldf", "switchf"]:
            for verify in [0, 1]:
                path.unlink(missing_ok=True)
                env.pop("PCSM_SAFE_VERIFY", None)
                if verify:
                    env["PCSM_SAFE_VERIFY"] = "1"
                cmd = [
                    "taskset",
                    "-c",
                    cpus,
                    "./" + b,
                    "exp/" + ds + ".bin",
                    catalog[k]["path"],
                    str(t),
                    "0",
                    "90",
                    "safe_parallel",
                ]
                msg = subprocess.check_output(cmd, text=True, env=env, timeout=115)
                info = dict(re.findall(r"(\w+)=(\d+)", msg))
                raw = path.read_bytes()
                if not rows:
                    ref = raw
                assert raw == ref
                assert raw.count(b"\n") == applied[k] == int(info["applied"]) > 0
                assert int(info["final"]) == int(audit[ds]["base"]) + applied[k]
                if verify:
                    assert "Verified graph edges=" + info["final"] in msg
                rows.append(
                    dict(
                        ds=ds,
                        size=size,
                        rank=rank,
                        q=catalog[k]["q"],
                        t=t,
                        binary=b,
                        verify=verify,
                        events=applied[k],
                        positive=info["pos"],
                        edges=info["final"],
                        sha256=hashlib.sha256(raw).hexdigest(),
                    )
                )
                print(ds, b, verify, "ok", flush=True)
    return rows


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        sets = [("AZ", 8, 0), ("LJ", 6, 0), ("LS", 7, 2), ("OK", 7, 0)]
        save(
            "graph_verified.csv",
            (
                r
                for i in range(0, len(sets), 2)
                for pair in pool.map(compare, enumerate(sets[i : i + 2]))
                for r in pair
            ),
        )
