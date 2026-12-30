"""Compare ordered result traces and physical graphs on the 20 reference prefixes."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from sweep import HERE, catalog, key, read, ENGINES
from check_trace import check
from report import write


def run(data, exe, out):
    refs = [r for r in read(HERE.parent / "safe-update-index/real-trace.csv") if r["algorithm"] == "tf"]
    assert len(refs) == len({(key(r), r["threads"]) for r in refs}) == 40
    records = []
    with TemporaryDirectory() as tmp:
        for ref in refs:
            assert ref["status"] == "OK"
            for engine in ENGINES:
                r = check(exe, data, catalog[key(ref)], int(ref["threads"]), engine,
                          Path(tmp) / "trace", node=4, layout="cost", verify=True, limit=4096)
                assert {k: str(v) for k, v in r.items()} == dict(ref, algorithm=engine), (ref, r)
                records.append(r)
                print(key(ref), ref["threads"], engine, "PASS", flush=True)
                write(out, records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("data", "exe", "out"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
