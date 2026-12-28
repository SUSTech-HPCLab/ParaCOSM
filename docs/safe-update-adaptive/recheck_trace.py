"""Trace inputs lost at 20 seconds that completed under the alternate order."""

from pathlib import Path
import os
import hashlib
import re
import subprocess
from tempfile import TemporaryDirectory
from adapt_stats import catalog, applied, key, read, save


def trace(root):
    rows = list(read("rtoutlier.csv"))
    lost = {key(r) for r in rows if r["binary"] == "switchf" and r["status"] == "timeout"}
    for r in rows:
        k = key(r)
        if k not in lost or r["binary"] != "otherf" or r["status"] != "ok":
            continue
        ref = None
        for b in ["otherf", "goldf", "widerf", "interleavef"]:
            for t in [32] if b in ("otherf", "goldf") else [16, 32]:
                cpus = ",".join(str(48 * (i // 16) + (i % 16) * 2) for i in range(t))
                for rep in range(3 if b == "widerf" else 1):
                    path = root / "trace"
                    path.unlink(missing_ok=True)
                    cmd = [
                        "taskset",
                        "-c",
                        cpus,
                        "./" + b,
                        "exp/" + k[0] + ".bin",
                        catalog[k]["path"],
                        str(t),
                        "0",
                        "20",
                        "safe_parallel",
                    ]
                    env = dict(
                        os.environ,
                        PCSM_SAFE_TRACE=str(path),
                        PCSM_SAFE_VERIFY="1",
                        GOMP_CPU_AFFINITY=cpus.replace(",", " "),
                        OMP_NUM_THREADS=str(t),
                        OMP_DYNAMIC="FALSE",
                        OMP_PROC_BIND="true",
                    )
                    p = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=100)
                    assert p.returncode == 0 or p.returncode == -14 and "READY " in p.stdout
                    record = dict(
                        ds=k[0],
                        size=k[1],
                        rank=k[2],
                        q=r["q"],
                        binary=b,
                        t=t,
                        rep=rep,
                        cap=20,
                        verify=1,
                        status="ok" if p.returncode == 0 else "timeout",
                    )
                    if p.returncode == 0:
                        fields = dict(re.findall(r"(\w+)=([\d.]+)", p.stdout))
                        raw = path.read_bytes()
                        if ref is None:
                            ref = raw
                        assert raw == ref and raw.count(b"\n") == applied[k] and fields["pos"] == r["pos"]
                        assert "Verified graph edges=" + r["final"] in p.stdout
                        record.update(
                            ms=fields["ms"],
                            applied=fields["applied"],
                            pos=fields["pos"],
                            alternate=fields["alternate"],
                            sha256=hashlib.sha256(raw).hexdigest(),
                        )
                    print(record, flush=True)
                    yield record


if __name__ == "__main__":
    with TemporaryDirectory(dir="exp") as d:
        save("recheck_trace.csv", trace(Path(d)))
