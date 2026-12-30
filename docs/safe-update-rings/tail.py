"""Two-factor diagnostic on the primary run's new timeouts. No production timing."""
import argparse
import json
import os
from pathlib import Path
from types import SimpleNamespace

from sweep import catalog, key, matrix, read
from summarize import FIELDS, signature, validate, write

MODES = ("cost", "layout", "paired", "both")
REPS = 8


def run(raw, files, data, exe, path):
    folders = {raw / mode: "cost" for mode in MODES}
    for folder in folders:
        folder.mkdir(parents=True, exist_ok=True)
    binary = matrix.digest(exe)
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                  seconds=24, layouts=folders)
    for (k, a, t), row in files.items():
        for rep in range(REPS):
            shift = rep % 4
            for mode in MODES[shift:] + MODES[:shift]:
                for flag in ("DIAG_DEFAULT", "DIAG_PAIR"):
                    os.environ.pop(flag, None)
                if mode in ("layout", "both"):
                    os.environ["DIAG_DEFAULT"] = "1"
                if mode in ("paired", "both"):
                    os.environ["DIAG_PAIR"] = "1"
                matrix.run(int(row["node"]), catalog[k], a, int(t), rep, {}, (raw / mode, exe, binary))
    rows = []
    for f in sorted(raw.glob("*/*.json")):
        r = json.loads(f.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"]
        rows.append(dict(r, variant=f.parent.name))
    write(path, rows, FIELDS + ["trained", "paired_samples"])


def check(dest, raw, inputs):
    path = dest / "tail-factors.csv"
    lost = {(key(r), r["algorithm"], r["threads"]) for r in read(dest / "timeouts.csv")
            if r["after"] == "TIMEOUT"}
    files = {(key(r), r["algorithm"], r["threads"]): r for r in read(dest / "trials.csv")
             if r["variant"] == "ref" and (key(r), r["algorithm"], r["threads"]) in lost}
    if inputs:
        run(raw, files, *inputs, path)
    expected = {(k, v, str(i)) for k in lost for v in MODES for i in range(REPS)}
    hashes = set()
    for r in read(path):
        k = key(r), r["algorithm"], r["threads"]
        expected.remove((k, r["variant"], r["rep"]))
        hashes.add(r["binary"])
        assert r["node"] == files[k]["node"] and r["layout"] == "cost"
        assert validate(r, seconds=24) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert signature(r) == signature(files[k])
            assert int(r["grain"]) == (8 if r["variant"] in ("layout", "both") else 2)
    assert not expected and len(hashes) == 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--inputs", nargs=2, type=Path, metavar=("DATA", "EXE"))
    check(**vars(parser.parse_args()))
