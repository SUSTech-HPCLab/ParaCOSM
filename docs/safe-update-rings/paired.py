"""Interleaved LiveJournal retention and within-term partition controls."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from sweep import active, catalog, key, matrix, PREVIOUS, read, TEAMS
from summarize import FIELDS, signature, validate, write, ratio
import json


def choose(study):
    # Order by cost, sample quantiles from the middle of each stratum.
    # LJ uses only historical costs. LS selects on the current run's
    # observed plan, before timing any run of the no-slicing executable.
    groups = defaultdict(list)
    for rows, ds in ((read(PREVIOUS / "trials.csv"), "LJ"), (study, "LS")):
        for r in rows:
            k = key(r)
            if k not in active or k[0] != ds or r["layout"] != "cost" or r["status"] != "OK":
                continue
            if ds == "LJ":
                groups[k].append(r)
            elif (r["variant"] == "work" and r["algorithm"] == "tf" and
                  r["kernel"] in ("cyclic_quotient", "quotient", "separator")):
                groups[k].append(r)
    samples = defaultdict(list)
    for k, rows in groups.items():
        if k[0] == "LJ":
            if len(rows) != 4:
                continue
            name = str(k[1])
        else:
            if len(rows) != 2 or len({r["kernel"] for r in rows}) != 1:
                continue
            if max(int(r["slices"]) for r in rows) <= 1:
                continue
            name = rows[0]["kernel"]
        samples[name].append((sum(float(r["ms"]) for r in rows), k))
    selected = []
    for name, group in sorted(samples.items()):
        count = min(3 if name.isdigit() else 5, len(group))
        for i in range(count):
            _, k = sorted(group)[(2 * i + 1) * len(group) // (2 * count)]
            selected.append(k)
    return selected


def engines(k):
    return ("tf", "sb") if k[0] == "LJ" else ("tf",)


def variants(k):
    return ("ref" if k[0] == "LJ" else "single", "work")


def run(files, data, before, single, release, raw):
    configs = {}
    for name, exe in zip(("ref", "single", "work"), (before, single, release)):
        (raw / name).mkdir(exist_ok=True, parents=True)
        configs[name] = (raw / name, exe, matrix.digest(exe))
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0, seconds=6,
                                  layouts={c[0]: "cost" for c in configs.values()})

    def lane(i):
        for j, k in enumerate(files[i::4]):
            for rep in range(3):
                for h, a in enumerate(engines(k)):
                    shift = i + j + rep + h
                    for m, t in enumerate((16, 32)[::(-1)**shift]):
                        for v in variants(k)[::(-1)**(shift + m)]:
                            matrix.run(2 * i, catalog[k], a, t, rep, {}, configs[v])

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))


def export(raw, out):
    rows = []
    for path in sorted(raw.glob("*/*.json")):
        r = json.loads(path.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"]
        rows.append(dict(r, variant=path.parent.name))
    write(out, rows, FIELDS)


def summarize(files, study, rows, output_path):
    expected = {(k, a, t, v, rep) for k in files
                for a, t, v, rep in product(engines(k), TEAMS, variants(k), ("0", "1", "2"))}
    prior = {key(r): signature(r) for r in study if r["status"] == "OK"}
    hashes = defaultdict(set)
    for r in study:
        hashes[r["variant"]].add(r["binary"])
    groups = defaultdict(list)
    for r in rows:
        k, a, t, v = key(r), r["algorithm"], r["threads"], r["variant"]
        expected.remove((k, a, t, v, r["rep"]))
        assert r["node"] == str(2 * (files.index(k) % 4)) and r["layout"] == "cost"
        hashes[v].add(r["binary"])
        assert validate(r) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert signature(r) == prior.setdefault(k, signature(r))
            if v == "single":
                assert int(r["slices"]) == 1
            groups[k, a, t, v].append(r)
    assert not expected and len(set.union(*hashes.values())) == len(hashes) == 3
    assert all(len(s) == 1 for s in hashes.values())
    output = []
    for k in files:
        for a, t in product(engines(k), TEAMS):
            v = variants(k)[0]
            before, after = groups[k, a, t, v], groups[k, a, t, "work"]
            plan = (after or before or [{}])[0].get("kernel", "")
            rec = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], algorithm=a, threads=t,
                       baseline=v, kernel=plan, baseline_ok=len(before), work_ok=len(after),
                       slices=after[0]["slices"] if after else "")
            for field in ("ms", "search", "init"):
                def center(group):
                    return median(float(r[field]) for r in group) if len(group) == 3 else ""
                x, y = center(before), center(after)
                rec.update({field + "_a": x, field + "_b": y, field + "_ratio": ratio(x, y) if x and y else ""})
            output.append(rec)
    write(output_path, output)
    print("paired trials", len(rows), "files", len(files), "all six complete",
          sum(bool(r["ms_ratio"]) for r in output), "of", len(output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--run", nargs=4, type=Path, metavar=("DATA", "REF", "SINGLE", "WORK"))
    parser.add_argument("--quotients", action="store_true", help="all internally sliced quotient controls")
    args = parser.parse_args()
    study = read(args.dest / "trials.csv")
    if args.quotients:
        from granularity import select
        files = list(select(study))
        name = "quotient-control"
    else:
        files = choose(study)
        name = "paired"
    path = args.dest / (name + "-trials.csv")
    if args.run:
        assert args.raw
        run(files, *args.run, args.raw)
    if args.raw:
        export(args.raw, path)
    summarize(files, study, read(path), args.dest / (name + ".csv"))
