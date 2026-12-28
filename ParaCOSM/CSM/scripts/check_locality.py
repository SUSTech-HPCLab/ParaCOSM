"""Check prefix exclusions and closing edges against exhaustive enumeration."""
import itertools
import os
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(root, exe, labels, extra, seed):
    rng = random.Random(seed)
    query = [(i, i+1) for i in range(len(labels)-1)] + extra
    # Labels 0 and 1 occur only at the anchor. Duplicating the final
    # insertion in reverse must not change the trace or committed graph.
    data = [0, 1, 1, 1] + [i for i in range(2, max(labels)+1) for _ in range(9)]
    allowed = {tuple(sorted((labels[u], labels[v]))) for u, v in query[1:]}
    es = [(u, v) for u, v in itertools.combinations(range(len(data)), 2)
          if (data[u], data[v]) in allowed and rng.random() < .65]
    adj = [set() for _ in data]
    for u, v in es:
        adj[u].add(v)
        adj[v].add(u)

    def graph(vertices, edges):
        return (''.join(f'v {i} {label}\n' for i, label in enumerate(vertices)) +
                ''.join(f'e {i} {j} 0\n' for i, j in edges))

    back = [[u for u, v in query if v == i] for i in range(len(labels))]

    def count(path):
        d = len(path)
        if d == len(labels):
            return 1
        return sum(count(path + [v]) for v in adj[path[d-1]]
                   if data[v] == labels[d] and v not in path
                   and all(v in adj[path[u]] for u in back[d]))

    (root/'q').write_text(graph(labels, query))
    (root/'d').write_text(graph(data, es))
    (root/'u').write_text(graph([], [(0, 1), (2, 0), (0, 3), (3, 0)]))
    counts = [count([0, v]) for v in (1, 2, 3)]
    assert min(counts) > 0 and len(set(counts)) > 1
    for threads, cap in itertools.product((1, 16, 32), (min(counts)+7, 4294967295)):
        trace = root/'trace'
        trace.unlink(missing_ok=True)
        out = subprocess.check_output(
            [exe, '-q', root/'q', '-d', root/'d', '-u', root/'u', '-a', 'parallel_graphflow',
             '-m', 'safe_parallel', '-t', str(threads), '--max-results', str(cap),
             '--report-initial', '0', '--print-prep', '0', '--auto-tuning', '0'],
            env=dict(os.environ, PCSM_SAFE_TRACE=str(trace), PCSM_SAFE_VERIFY='1'),
            text=True, timeout=60)
        prefix = itertools.accumulate(min(cap, n) for n in counts)
        assert trace.read_text().splitlines() == [f'{i} {n} 0' for i, n in enumerate(prefix)], out
        assert f'Verified graph edges={len(es)+3}' in out
        print('PASS', seed, threads, cap, *counts)


if __name__ == '__main__':
    with TemporaryDirectory() as folder:
        check(Path(folder), sys.argv[1], list(range(8)), [(2, 7), (4, 7)], 710)
        check(Path(folder), sys.argv[1], [0, 1, 2, 3, 4, 5, 2, 4], [(0, 3), (2, 7)], 711)
        check(Path(folder), sys.argv[1], [0, 1, 2, 3, 4, 5, 3, 2], [(0, 7), (2, 5)], 712)
