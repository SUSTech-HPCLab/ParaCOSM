"""Retest every new timeout on its original cores without replacing the original result."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

from sweep import catalog, matrix, key, read
from summarize import FIELDS, signature, validate, write


def recheck(dest, raw, run, diagnostic):
    path = dest / ("tail-check.csv" if diagnostic else "recheck.csv")
    budget = 24 if diagnostic else 6
    reps = 8 if diagnostic else 6
    variants = ("ref", "work", "bits") if diagnostic else ("ref", "work")
    study = {(key(r), r["algorithm"], r["threads"], r["variant"]): r for r in read(dest / "trials.csv")}
    lost = [(key(r), r["algorithm"], r["threads"]) for r in read(dest / "timeouts.csv")
            if r["after"] == "TIMEOUT"]
    if run:
        data, before, release = run
        folders = {raw / v: ("bits" if v == "bits" else "cost") for v in variants}
        for folder in folders:
            folder.mkdir(parents=True, exist_ok=True)
        matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                      seconds=budget, layouts=folders)
        configs = [(d, exe, matrix.digest(exe)) for d, exe in zip(folders, (before, release, release))]
        for k, a, t in lost:
            node = int(study[k, a, t, "work"]["node"])
            for rep in range(reps):
                shift = rep % len(configs)
                for config in configs[shift:] + configs[:shift]:
                    matrix.run(node, catalog[k], a, int(t), rep, {}, config)
        rows = []
        for f in sorted(raw.glob("*/*.json")):
            r = json.loads(f.read_text())
            assert r["sha256"] == catalog[key(r)]["sha256"]
            rows.append(dict(r, variant=f.parent.name))
        write(path, rows, FIELDS)
    expected = {(k, a, t, v, str(i)) for k, a, t in lost for i in range(reps) for v in variants}
    for r in read(path):
        k, a, t, v = key(r), r["algorithm"], r["threads"], r["variant"]
        expected.remove((k, a, t, v, r["rep"]))
        orig = study[k, a, t, "work" if v == "bits" else v]
        assert r["layout"] == ("bits" if v == "bits" else "cost")
        assert all(r[f] == orig[f] for f in ("node", "binary"))
        assert validate(r, seconds=budget) in ("TIMEOUT", "OK")
        if r["status"] == "OK":
            assert signature(r) == signature(study[k, a, t, "ref"])
    assert not expected


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--run", nargs=3, type=Path, metavar=("DATA", "REF", "WORK"))
    parser.add_argument("--diagnostic", action="store_true")
    recheck(**vars(parser.parse_args()))
