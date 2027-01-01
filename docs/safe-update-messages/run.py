"""One process per case. Launch one copy per disjoint 32-core lane."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import time

HERE = Path(__file__).resolve().parent
MANIFEST = HERE.parent / "safe-update-cross"
ENGINES = ("tf", "sb", "ns", "cg")
LIMIT = 1800


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def usage(cpus):
    ticks = os.sysconf("SC_CLK_TCK")
    rows = {}
    for line in Path("/proc/stat").read_text().splitlines():
        key, *v = line.split()
        if key.startswith("cpu") and key[3:].isdigit():
            rows[int(key[3:])] = sum(map(int, v[:3])) / ticks
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return sum(rows[c] for c in cpus), sum(rows[c ^ 1] for c in cpus), child.ru_utime + child.ru_stime


def measure(args, r, engine, threads, cpus, binary):
    name = f"{r['ds']}-8-{r['rank']}-{engine}-{threads}"
    dest = args.out / (name + ".json")
    info = dict(
        r,
        algorithm=engine,
        threads=threads,
        cpus=cpus,
        binary=binary,
        mode="safe_parallel",
        cap=LIMIT,
        limit=0,
        layout="cost",
    )
    if dest.exists():
        prev = json.loads(dest.read_text())
        assert all(prev[k] == v for k, v in info.items())
        return
    query = args.data / r["path"]
    assert digest(query) == r["sha256"]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "PCSM_"))}
    env.update(
        OMP_NUM_THREADS=str(threads),
        OMP_DYNAMIC="FALSE",
        OMP_PROC_BIND="true",
        GOMP_CPU_AFFINITY=" ".join(map(str, cpus)),
        PCSM_SAFE_DCS="cost",
    )
    cmd = [
        "taskset",
        "-c",
        ",".join(map(str, cpus)),
        args.exe.resolve(),
        args.data / "exp" / (r["ds"] + ".bin"),
        query,
        str(threads),
        "0",
        str(LIMIT),
        "safe_parallel",
        engine,
    ]
    print("start", name, r["q"], time.ctime(), flush=True)
    a = usage(cpus)
    info["started_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    begin = time.monotonic()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=LIMIT + 120)
        msg, rc, error = p.stdout, p.returncode, p.stderr.strip()
    except subprocess.TimeoutExpired as ex:
        msg, rc, error = (ex.stdout or b"").decode(errors="replace"), None, "watchdog expired"
    info["wall"] = round(time.monotonic() - begin, 6)
    busy, smt, child = (y - x for x, y in zip(a, usage(cpus)))
    info.update(cpu_s=round(child, 5), other_est_s=round(busy - child, 5), smt_s=round(smt, 5), rc=rc)
    for line in msg.splitlines():
        if line.startswith(("PREP ", "READY ", "Index ", "Accounting ", "Parallel ", "DONE ")):
            for k, v in re.findall(r"(\w+)=(\S+)", line):
                info["kernel" if k == "algorithm" else k] = v
    if rc == 0 and "DONE " in msg:
        status = "OK"
    elif rc == -14 and "READY " in msg:
        status = "TIMEOUT"
    elif rc == -6 and r["valid"] == "disconnected" and "disconnected query" in error and "READY " not in msg:
        status = "UNSUPPORTED"
    else:
        status = "ERROR"
    if error:
        info["error"] = error[-400:]
    info["status"] = status
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(info))
    tmp.replace(dest)
    print("done", name, r["q"], status, info.get("ms"), info.get("pos"), info["other_est_s"], flush=True)
    if status == "ERROR":
        raise RuntimeError(info)


def cases(datasets, subset):
    baseline = read(HERE / "before.csv")
    delayed = {(r["ds"], r["rank"]) for r in baseline if r["status"] == "TIMEOUT"}
    for ds in datasets.split(","):
        files = [r for r in read(MANIFEST / "catalog.csv") if r["ds"] == ds and r["size"] == "8"]
        assert len(files) == 100
        files.sort(key=lambda r: ((ds, r["rank"]) not in delayed, int(r["rank"])))
        for r in files:
            hard = (ds, r["rank"]) in delayed
            if subset == "hard" and not hard or subset == "rest" and hard:
                continue
            for i, a in enumerate(ENGINES):
                yield r, a, (16, 32)[:: (-1) ** (i + int(r["rank"]))]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("data", "exe", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--lane", type=int, required=True)
    parser.add_argument("--lanes", type=int, required=True)
    parser.add_argument("--cpus", required=True, help="32 distinct physical CPU ids, 16 per socket")
    parser.add_argument("--datasets", default="LS,AZ,LJ,OK")
    parser.add_argument("--subset", choices=("hard", "rest", "all"), default="all")
    args = parser.parse_args()
    assert 0 <= args.lane < args.lanes
    cpus = list(map(int, args.cpus.split(",")))
    assert len(cpus) == len({c // 2 for c in cpus}) == 32 and min(cpus) >= 0
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    args.out.mkdir(parents=True, exist_ok=True)
    binary = digest(args.exe)
    for i, (r, engine, order) in enumerate(cases(args.datasets, args.subset)):
        if (i // 4 + i % 4) % args.lanes != args.lane:
            continue
        for threads in order:
            if (args.out / "stop").exists():
                raise SystemExit(0)
            measure(args, r, engine, threads, cpus[:threads], binary)
    print("finished", args.lane, time.ctime(), flush=True)
