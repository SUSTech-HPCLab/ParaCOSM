"""Compare releases with the same manifest, caps and task placement."""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BUDGET = HERE.parent / "safe-update-budget"
sys.path.insert(0, str(BUDGET))
import analyze
# Older drivers added by analyze also contain a repeat module.
sys.path.insert(0, str(BUDGET))
import diagnostics
import repeat
from analyze import prior, read, write

# The immediate predecessor is the budget release. Two baseline
# algorithms also get fresh full runs on the same socket pairs.
analyze.RINGS = diagnostics.RINGS = repeat.RINGS = BUDGET
EXTRA = "reused_factors static_blocks fill_pairs fill_bytes eliminated block_ms support_ms bridges triple_cores".split()
prior.FIELDS = list(dict.fromkeys(prior.FIELDS + analyze.EXTRA + EXTRA))


def details(data, dest):
    records = []
    for k, group in sorted(data.items()):
        for a in analyze.ENGINES:
            for t in analyze.TEAMS:
                r = group["work", a, t]
                if r["status"] != "OK":
                    continue
                assert 0 <= int(r["fill_bytes"]) <= 2**31
                if not any(int(r[f]) for f in ("eliminated", "triple_cores", "bridges")):
                    continue
                assert k[0] == "LS" and r["kernel"] in ("quotient", "cyclic_quotient")
                old = group["ref", a, t]
                fields = ("ds size rank q algorithm threads kernel terms slices active rss_kb init "
                          "aux_ms search write ms pos wraps changed at_cap").split() + EXTRA
                records.append(dict(**{f: r[f] for f in fields}, previous=old["status"],
                                    previous_ms=old["ms"]))
    if records:
        write(dest / "plans.csv", records)
    print("blocked or projected runs", len(records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--raw", type=Path, help="directory containing ref/ and work/")
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--data", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.repeat:
        if args.raw:
            repeat.measure(args.data, args.raw, args.out)
        repeat.report(args.out)
    else:
        trials = args.out / "trials.csv"
        if args.raw:
            prior.export(args.raw, trials, False)
        data = analyze.audit(read(trials), args.partial)
        if data:
            analyze.summarize(data, args.out)
            details(data, args.out)
            if not args.partial:
                diagnostics.report(data, args.out)
