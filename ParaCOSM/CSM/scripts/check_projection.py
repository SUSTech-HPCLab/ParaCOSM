"""Differential prefix tests for compact labels, edge types and sparse replay."""
import itertools
import os
import subprocess
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

from check_safe_parallel import case


def check(exe):
    with TemporaryDirectory() as tmp:
        for seed in range(32):
            rng = random.Random(567 + seed)
            n = 4 + seed % 5
            typed = seed % 4 < 2
            palette = (0, 23, 17, 41, 3) if seed % 4 else (0, 1, 2)
            qlabels = list(rng.choices(palette, k=n))
            qlabels[0] = palette[-2]
            qlabels[-1] = palette[1]
            data = qlabels + [qlabels[1], qlabels[-2], max(palette)]
            def label():
                return rng.choice([0, 5, 13]) if typed else 0
            edges = {(rng.randrange(i), i): label() for i in range(1, n)}
            if typed:
                edges[0, 1] = 13
            for x, y in itertools.combinations(range(n), 2):
                if rng.random() < 0.25:
                    edges.setdefault((x, y), label())
            cycle = not typed and n >= 5 and all(sum(i in e for e in edges) == 2 for i in range(n))
            case(Path(tmp), exe, edges, data, qlabels, seed * 2 + int(typed), cycle, True)
    print("32 labelled cases matched exhaustive per-prefix counts at 16/32 threads and caps 1/UINT_MAX")


def one_label(exe):
    with TemporaryDirectory() as tmp:
        for seed in range(24):
            n = 4 + seed % 3
            rng = random.Random(8129 + seed)
            edges = {(rng.randrange(i), i): rng.randrange(2) for i in range(1, n)}
            edges[0, 1] = 1
            for x, y in itertools.combinations(range(n), 2):
                if rng.random() < 0.22:
                    edges.setdefault((x, y), rng.randrange(2))
            case(Path(tmp), exe, edges, [0] * (n + 1), [0] * n, 2 * seed + 1, False, True)
    print("24 single-vertex-label cases matched exhaustive prefix counts")


def sparse(exe):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for label, edge in ((23, 0), (23, 5), (0, 5)):
            # A high unused ID forces holes and sparse replay. A triangle
            # has six embeddings per new common neighbour.
            data = ''.join(f'v {i} {label}\n' for i in range(240))
            (root/'d').write_text(data + f'v 400000 {label}\n')
            (root/'q').write_text(''.join(f'v {i} {label}\n' for i in range(3))
                                  + ''.join(f'e {i} {(i+1)%3} {edge}\n' for i in range(3)))
            stream = list(itertools.combinations(range(240), 2))
            random.Random(712).shuffle(stream)
            stream = stream[:19000]
            stream[13000:13000] = [(y, x) for x, y in stream[98:121]]
            (root/'u').write_text(''.join(f'e {x} {y} {edge}\n' for x, y in stream))
            adj = [set() for _ in range(240)]
            expected, count = [], 0
            for j, (x, y) in enumerate(stream):
                if y in adj[x]:
                    continue
                count += 6 * len(adj[x] & adj[y])
                expected.append(f'{j} {count} 0')
                adj[x].add(y)
                adj[y].add(x)
            trace = root/'trace'
            for t in (16, 32):
                cmd = [exe, '-q', root/'q', '-d', root/'d', '-u', root/'u', '-a', 'parallel_graphflow',
                       '-m', 'safe_parallel', '-t', str(t), '--auto-tuning', '0', '--report-initial', '0']
                log = subprocess.check_output(cmd, text=True, timeout=60,
                                              env=dict(os.environ, PCSM_SAFE_TRACE=str(trace)))
                assert trace.read_text().splitlines() == expected, (label, edge, t, log)
                assert 'head_slots=38001 ' in log and 'partitions=3 ' in log, log
    print("6 sparse streams with holes, reverse duplicates and 3 partitions matched the triangle oracle")


if __name__ == '__main__':
    check(sys.argv[1])
    one_label(sys.argv[1])
    sparse(sys.argv[1])
