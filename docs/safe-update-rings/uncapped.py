"""Check saturated LS decompositions in a separate instrumented build."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from sweep import active, catalog, key, matrix, read, TEAMS
from summarize import write

MAX = (1 << 64) - 1


def run(data, exe, results, dest, extra_traces=()):
    study = {key(r): r for r in read(results) if r["variant"] == "work" and r["status"] == "OK"}
    rows = []
    for ref in read(dest / "static.csv"):
        if not int(ref["at_cap"]) and key(ref) not in extra_traces:
            continue
        k = key(ref)
        r = study[k]
        query = data / catalog[k]["path"]
        assert matrix.digest(query) == catalog[k]["sha256"]
        hashes = set()
        for t in TEAMS:
            with TemporaryDirectory() as tmp:
                raw = Path(tmp) / "counts.bin"
                cpus = [str((4 + i // 8) * 48 + 32 + 2 * (i % 8)) for i in range(int(t))]
                env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "PCSM_"))}
                env.update(OMP_NUM_THREADS=t, OMP_DYNAMIC="FALSE", OMP_PROC_BIND="true",
                           GOMP_CPU_AFFINITY=" ".join(cpus), PCSM_SAFE_DCS="cost", RAW_COUNTS=str(raw))
                command = ["taskset", "-c", ",".join(cpus), exe.resolve(), data / "exp/LS.bin",
                           query, t, "0", "90", "safe_parallel", r["algorithm"]]
                subprocess.run(command, env=env, check=True, stdout=subprocess.DEVNULL, timeout=180)
                payload = raw.read_bytes()
            assert len(payload) == 16 * active[k]
            digest = hashlib.sha256(payload).hexdigest()
            hashes.add(digest)
            full = hits = bounded = changed = 0
            for offset in range(0, len(payload), 16):
                count = int.from_bytes(payload[offset:offset + 16], sys.byteorder)
                hits += count >= MAX
                changed += count > 0
                bounded += min(MAX, count)
                full += count
            assert hits == int(ref["at_cap"]) and changed == int(r["changed"])
            assert full == int(ref["delta"]) and bounded == int(ref["reported"])
            assert bounded == int(r["pos"]) + (int(r["wraps"]) << 64)
            rows.append(dict(ds=k[0], size=k[1], rank=k[2], q=ref["q"], threads=t, algorithm=r["algorithm"],
                             kernel=ref["kernel"], cap_hits=hits, changed=changed, bounded=bounded,
                             full=full, raw_sha256=digest, binary=matrix.digest(exe)))
            print("PASS", k, t, full, bounded, flush=True)
        assert len(hashes) == 1
    if rows:
        write(dest / "uncapped.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("data", "exe", "results", "dest"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
