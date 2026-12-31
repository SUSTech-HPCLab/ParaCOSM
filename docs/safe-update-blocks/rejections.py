"""Diagnose the remaining TF timeouts with markers pinned to the measured sources."""
import argparse
from pathlib import Path
from study import BUDGET
import reasons
from sweep import matrix

SITES = {
    "quotient.hpp": {227: "size", 233: "roles", 238: "payoff", 241: "too_few_roles",
                     251: "histogram", 257: "enumeration", 264: "arithmetic",
                     277: "projection", 279: "tasks", 281: "cores", 345: "workspace_or_work"},
    "partitions.inl": {185: "cycle", 229: "orientation", 244: "propagation", 247: "reroot"},
    "sparse_core.hpp": {74: "ordering", 160: "tuple_or_visit_limit"},
    "core_plan.inl": {153: "pivot_incidences", 160: "pair_table", 172: "pair_scan",
                      186: "pair_estimate", 201: "pair_insert", 209: "pair_intersection"},
    "block_plan.inl": {84: "block_enumeration", 88: "block_arithmetic",
                       170: "no_contraction", 175: "block_finish"},
    "blocked.inl": {317: "bridge_direction", 332: "bridge_space", 439: "no_step",
                    449: "fill", 452: "marginal", 487: "orientation_after_fold", 493: "bridge"},
    "triple_plan.inl": {108: "leg_size", 114: "star_work", 128: "pair_capacity",
                        134: "triple_capacity", 154: "cross_capacity"},
}

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    p.add_argument("--compile", type=Path, nargs=3, metavar=("SRC", "BUILD", "MAIN"))
    p.add_argument("--data", type=Path)
    p.add_argument("--root", type=Path, default=Path("."))
    args = p.parse_args()
    if args.compile:
        src = args.compile[0]
        for line in (BUDGET.parent / "safe-update-blocks/source.sha256").read_text().splitlines():
            digest, name = line.split()
            if name.startswith("ParaCOSM/CSM/core/"):
                assert matrix.digest(src / Path(name).relative_to("ParaCOSM/CSM")) == digest, name
        reasons.build(*args.compile, args.root, sites=SITES)
    if args.data:
        reasons.run(args.dest, args.data, args.root)
    if not args.compile or args.data:
        reasons.report(args.dest)
