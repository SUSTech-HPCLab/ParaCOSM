"""Compare the fixed and cost policies on the same Safe Update adapters and inputs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

from sweep import HERE, active, catalog, key, matrix, read


def controls():
    entries = read(HERE.parent / "safe-update-index/real-trace.csv")
    files = sorted({key(r) for r in entries})
    assert len(files) == len({k[:2] for k in files}) == 20 and all(k in active for k in files)
    return files


def run(data, exe, out):
    folders = {out / mode: mode for mode in ("byte", "cost")}
    for folder in folders:
        folder.mkdir(parents=True, exist_ok=True)
    configs = [(folder, exe, matrix.digest(exe)) for folder in folders]
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                  seconds=6, layouts=folders)

    # Rotate datasets across lanes and alternate the order of the paired
    # binaries. Keep the input, physical cores and timeout identical.
    def lane(i):
        for j, k in enumerate(controls()[i::4]):
            for rep in range(3):
                for a, algorithm in enumerate(("ns", "cg")):
                    shift = i + j + rep + a
                    for n, t in enumerate((16, 32)[::(-1)**shift]):
                        for config in configs[::(-1)**(shift + n)]:
                            matrix.run(2 * i, catalog[k], algorithm, t, rep, {}, config)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for p in ("data", "exe", "out"):
        parser.add_argument(p, type=Path)
    run(**vars(parser.parse_args()))
