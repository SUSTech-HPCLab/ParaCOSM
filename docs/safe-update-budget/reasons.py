"""Annotate rejection sites on a private build. Stop before replay or writing."""
import argparse
from collections import Counter
import os
from pathlib import Path
import re
import shutil
import subprocess

from analyze import key, read, write, catalog
from sweep import matrix


def build(src, build, main, root, sites=None):
    exe = root.resolve() / "explain-plan"
    directory = root.resolve() / "explain-source"
    directory.mkdir()
    original = src / "core/inter_executor"
    shutil.copytree(original / "safe_update", directory / "safe_update")
    entry = (original / "safe_updates.cpp").read_text()
    marker = "        Pipeline pipeline(threads, selected.size());"
    assert entry.count(marker) == 1
    entry = entry.replace(marker, '''        std::fprintf(stderr, "PLAN %s\\n", plan.kernel());
        std::_Exit(0);
        Pipeline pipeline(threads, selected.size());''')
    (directory / "safe_updates.cpp").write_text('#include <cstdio>\n' + entry)
    # Line numbers pinned to the source manifest. No change to the
    # condition or returned value. Only trace the first-level reason
    # and selected subordinate rejection sites.
    sites = sites or {
        "quotient.hpp": {190: "size", 196: "roles", 201: "payoff", 204: "too_few_roles",
                         214: "histogram", 220: "enumeration", 227: "arithmetic",
                         235: "projection", 237: "tasks", 239: "cores", 293: "workspace"},
        "partitions.inl": {134: "cycle", 178: "orientation", 193: "propagation", 196: "reroot"},
        "sparse_core.hpp": {74: "ordering", 160: "tuple_or_visit_limit"},
        "core_plan.inl": {155: "pair_table", 167: "pair_scan", 181: "pair_estimate",
                          196: "pair_insert", 204: "pair_intersection"},
    }
    for name, markers in sites.items():
        path = directory / "safe_update" / name
        lines = path.read_text().splitlines(True)
        for lineno, reason in markers.items():
            line = lines[lineno-1]
            assert line.strip() == "return false;", (name, lineno, line)
            lines[lineno-1] = line.replace("return false;",
                'return (std::fprintf(stderr, "REJECT ' + reason + '\\n"), false);')
        if name == "sparse_core.hpp":
            lines[159] = lines[159].replace('"REJECT tuple_or_visit_limit', '"REJECT %s').replace(
                '"), false);', '", produced > capacity ? (charged > budget ? "both_limits" : "tuple_limit")'
                ' : (charged > budget ? "visit_limit" : "interrupted")), false);')
        path.write_text("".join(lines))
    obj = exe.with_suffix(".o")
    subprocess.run(["g++-12", "-std=gnu++20", "-O3", "-fopenmp", "-DNDEBUG", "-DPCSM_CPU_ONLY",
                    "-I"+str(src.resolve()), "-I"+str(src.resolve()/"external"), "-c",
                    directory/"safe_updates.cpp", "-o", obj], check=True)
    args = (build / "CMakeFiles/csm.dir/link.txt").read_text().split()
    for i, arg in enumerate(args):
        if arg.endswith("/main.cpp.o"):
            args[i] = main.resolve()
        elif arg.endswith("/safe_updates.cpp.o"):
            args[i] = obj
        elif arg == "bin/csm":
            args[i] = exe
    assert exe in args and obj in args and main.resolve() in args
    subprocess.run(args, cwd=build, check=True)


def run(dest, data, root):
    exe = root.resolve() / "explain-plan"
    cpus = [str((4+i//8)*48 + 32 + 2*(i%8)) for i in range(32)]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "PCSM_"))}
    env.update(OMP_NUM_THREADS="32", OMP_DYNAMIC="FALSE", OMP_PROC_BIND="true",
               GOMP_CPU_AFFINITY=" ".join(cpus), PCSM_SAFE_DCS="cost")
    rows = []
    for r in read(dest / "residual.csv"):
        k = key(r)
        query = data / catalog[k]["path"]
        assert matrix.digest(query) == r["sha256"]
        command = ["taskset", "-c", ",".join(cpus), exe, data/"exp/LS.bin",
                   query, "32", "0", "30", "safe_parallel", "tf"]
        result = subprocess.run(command, env=env, capture_output=True, text=True, check=True, timeout=90)
        reasons = re.findall(r"^REJECT (\w+)$", result.stderr, re.M)
        plan, = re.findall(r"^PLAN (\w+)$", result.stderr, re.M)
        rows.append(dict(ds=r["ds"], size=r["size"], rank=r["rank"], q=r["q"], status=r["status"],
                         kernel=plan, rejection=reasons[-1] if reasons else "no_marker",
                         detail=" ".join(sorted(set(reasons[:-1]))), binary=matrix.digest(exe)))
        print(k, plan, rows[-1]["rejection"], rows[-1]["detail"], flush=True)
    write(dest / "reasons.csv", rows)


def report(dest):
    source = {key(r): r for r in read(dest / "residual.csv")}
    rows = read(dest / "reasons.csv")
    assert set(source) == {key(r) for r in rows} and len(source) == len(rows)
    assert len({r["binary"] for r in rows}) == 1
    assert all(r["status"] == source[key(r)]["status"] and r["q"] == catalog[key(r)]["q"] for r in rows)
    print(Counter((r["rejection"], r["detail"]) for r in rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    p.add_argument("--compile", type=Path, nargs=3, metavar=("SRC", "BUILD", "MAIN"))
    p.add_argument("--data", type=Path)
    p.add_argument("--root", type=Path, default=Path("."))
    args = p.parse_args()
    if args.compile:
        build(*args.compile, args.root)
    if args.data:
        run(args.dest, args.data, args.root)
    if not args.compile or args.data:
        report(args.dest)
