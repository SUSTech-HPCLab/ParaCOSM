"""Recheck the highlighted queries with interleaved binaries on disjoint socket pairs."""

import csv
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

focus = ["8v/Q_33", "7v/Q_2", "8v/Q_19", "8v/Q_4"]
lanes = [
    focus[:1] + ["8v/Q_28"],
    focus[1:2] + ["8v/Q_58"],
    focus[2:3] + ["8v/Q_2"],
    focus[3:] + ["8v/Q_24"],
]


def replicated():
    for x in csv.DictReader(open("previous/distinct100.csv")):
        log = Path("runs") / f"new-{x['id']}-32-1.log"
        if re.search(r"replica_bytes=[1-9]", log.read_text()):
            yield x["path"][3:]


def lane(i):
    primary = lanes[i]
    extras = [q for q in replicated() if q not in sum(lanes, [])][i::4]
    for trial in range(1, 4):
        for k, q in enumerate(primary + extras):
            full = q in primary
            targets = ["old", "new", "oldtail", "nocopy"] if full else ["new", "nocopy"]
            shift = (trial + i + k) % len(targets)
            threads = [16, 32] if (trial + i + k) % 2 else [32, 16]
            for t in threads:
                for exe in targets[shift:] + targets[:shift]:
                    stem = q.replace("/", "") + "-" + str(t) + "-" + str(trial) + "-" + exe
                    with open("controls/" + stem + ".log", "w") as f:
                        subprocess.run(
                            ["./bench", exe, "az/" + q, str(t), "safe_parallel", str(i * 2)],
                            stdout=f,
                            stderr=subprocess.STDOUT,
                            check=True,
                        )
                    print(stem, flush=True)


def read_samples(i):
    for q in list(replicated())[i::4]:
        with open("placement/" + q.replace("/", "") + ".log", "w") as f:
            subprocess.run(
                ["./bench", "readcheck", "az/" + q, "32", "safe_parallel", str(i * 2)],
                stdout=f,
                stderr=subprocess.STDOUT,
                check=True,
            )


if __name__ == "__main__":
    for folder, fn in [("controls", lane), ("placement", read_samples)]:
        Path(folder).mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=4) as tp:
            list(tp.map(fn, range(4)))
