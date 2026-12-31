"""Repeat timeout transitions and probe unresolved long cyclic inputs separately."""
import argparse
from pathlib import Path

from study import BUDGET
import losses
import residual

losses.RINGS = BUDGET

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    p.add_argument("experiment", choices=("losses", "residual"))
    p.add_argument("--data", type=Path)
    p.add_argument("--root", type=Path)
    args = p.parse_args()
    module = losses if args.experiment == "losses" else residual
    if args.data:
        module.measure(args.data, args.root, args.dest)
    else:
        module.report(args.dest)
