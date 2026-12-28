"""Paired controls on the same disjoint socket pairs as the main sweep."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

# Entries in these tables select benchmark files only.
lanes = [[33, 61], [30, 6, 26], [59, 19, 27, 71], [12, 4, 32]]
primary = [59, 12, 30, 33, 4, 19, 27, 6]
indexed = [4, 6, 26, 27, 32, 33, 61, 71]


def schedule(i):
    for r in range(1, 4):
        for j, q in enumerate(lanes[i]):
            exes = ["new"]
            if q in primary:
                exes += ["old", "fixed"]
            if q in indexed:
                exes.append("separate")
            order = (i + j + r) % len(exes)
            for t in [32, 16] if (i + j + r) % 2 else [16, 32]:
                for exe in exes[order:] + exes[:order]:
                    yield q, t, r, exe
    for r in range(1, 5):
        for exe in ["diag_old", "diag_new"] if r % 2 else ["diag_new", "diag_old"]:
            yield lanes[i][0], 32, r, exe


def lane(i):
    for q, t, r, exe in schedule(i):
        file = Path("controls") / f"{q}-{t}-{r}-{exe}.log"
        with file.open("w") as log:
            subprocess.run(
                ["./bench", exe, "az/8v/Q_" + str(q), str(t), "safe_parallel", str(2 * i)],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        print(file, flush=True)


if __name__ == "__main__":
    Path("controls").mkdir()
    with ThreadPoolExecutor(max_workers=4) as executor:
        list(executor.map(lane, range(4)))
