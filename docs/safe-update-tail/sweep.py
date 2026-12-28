#!/usr/bin/env python3
import concurrent.futures
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

pool = [0, 2, 4, 6]
root = Path("runs")


def run(qrow, exe, t, r, verify=False):
    idx, path, node = qrow
    tag = f"{exe}-{idx}-{t}-{r}"
    log = root / (tag + ".log")
    record = root / (tag + ".json")
    if record.exists() and json.loads(record.read_text()).get("ok"):
        return json.loads(record.read_text())
    env = dict(os.environ)
    for k in ["PCSM_SAFE_TRACE", "PCSM_SAFE_VERIFY", "OMP_THREAD_LIMIT", "PCSM_TEST_GAP"]:
        env.pop(k, None)
    tr = root / (tag + ".trace")
    if verify:
        env.update(PCSM_SAFE_TRACE=str(tr), PCSM_SAFE_VERIFY="1")
    cmd = [
        "/usr/bin/time",
        "-f",
        "%e %M",
        "-o",
        str(root / (tag + ".wall")),
        "./bench",
        exe,
        path,
        str(t),
        "safe_parallel",
        str(node),
    ]
    with open(log, "w") as out:
        proc = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, env=env)
    s = log.read_text(errors="replace")
    a = dict(re.findall(r"(\w+)=([\w.+-]+)", s))
    result = dict(q=idx, path=path, node=node, exe=exe, threads=t, trial=r, rc=proc.returncode, ok=False)
    try:
        assert proc.returncode == 0 and "244341 edge updates." in s
        result["ms"] = float(re.search(r"Incremental Matching: ([\d.]+)ms", s)[1])
        for k in ["positive matches", "negative matches", "unsafe updates"]:
            result[k.split()[0]] = int(re.search(r"(\d+) " + k, s)[1])
        for k in "applied active jobs min_jobs max_jobs head_loads advances partitions splits shared stolen nested nested_candidates relayed max_level domains remote_loads remote_candidates remote_borrows".split():
            result[k] = int(a[k])
        for k in "init search write tail pipeline span_ms begin_ms end_ms".split():
            result[k] = float(a.get(k, "0"))
        assert 0 < result["span_ms"] <= result["pipeline"] and result["write"] >= 0
        result["writers"] = int(a.get("writers", "1"))
        result["algo"] = a["algorithm"]
        assert result["jobs"] == result["applied"] and result["negative"] == 0
        if verify:
            assert f"Verified graph edges={2199067 + result['applied']}" in s
            raw = tr.read_bytes()
            assert raw.count(b"\n") == result["applied"]
            result["trace"] = hashlib.sha256(raw).hexdigest()
            if idx in [1, 7, 8] and Path(f"refs/8v-Q_{idx}.trace").exists():
                assert raw == Path(f"refs/8v-Q_{idx}.trace").read_bytes()
            tr.unlink()
        result["ok"] = True
    except Exception as exc:
        result["error"] = repr(exc)
    record.write_text(json.dumps(result) + "\n")
    print(
        tag,
        result.get("ms", "-"),
        result.get("positive", "-"),
        "ok" if result["ok"] else result.get("error"),
        flush=True,
    )
    return result


import csv

catalog = list(csv.DictReader(open("catalog.csv")))
previous = {
    r["path"]: r
    for name in ("complete8v", "distinct100")
    for r in csv.DictReader(open(f"previous/{name}.csv"))
}
assert len(previous) == len(catalog) == 129


def lane(node):
    items = [row for row in catalog if int(row["node"]) == node]
    for r in (1, 2, 3):
        for i, row in enumerate(items):
            path = row["path"]
            for t in [16, 32] if (i + r) % 2 == 0 else [32, 16]:
                result = run((int(row["id"]), path, node), "new", t, r)
                assert result["ok"], result
                for k in ("positive", "negative", "unsafe", "applied"):
                    assert int(previous[path][k]) == result[k], (path, k, result)
    print("DONE", node, flush=True)


if __name__ == "__main__":
    root.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as tp:
        list(tp.map(lane, pool))
