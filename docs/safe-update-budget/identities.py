"""Count duplicate labelled inputs conservatively, preserving vertex numbers."""
import argparse
from hashlib import sha256
from pathlib import Path
from analyze import active, catalog, write
from collections import Counter


def fingerprint(path, row):
    payload = path.read_bytes()
    assert sha256(payload).hexdigest() == row["sha256"], path
    vertices, edges = [], []
    for line in payload.decode().splitlines():
        if not line.strip():
            continue
        kind, *data = line.split()
        if kind == "v":
            v, color = map(int, data)
            vertices.append((v, color))
        else:
            assert kind == "e", (path, kind)
            x, y, t = map(int, data)
            edges.append((min(x, y), max(x, y), t))
    assert len(vertices) == int(row["size"]) and len(edges) == int(row["m"])
    return sha256(repr((sorted(vertices), sorted(edges))).encode()).hexdigest()


def run(data, dest):
    rows = []
    seen = Counter()
    for k in sorted(active):
        r = catalog[k]
        value = fingerprint(data / r["path"], r)
        rows.append(dict(ds=k[0], size=k[1], rank=k[2], q=r["q"], sha256=r["sha256"], numbered=value))
        seen[k[0], value] += 1
    write(dest, rows)
    print("files", len(rows), "distinct numbered", len(seen),
          "by dataset", Counter(ds for ds, digest in seen))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("dest", type=Path)
    run(**vars(parser.parse_args()))
