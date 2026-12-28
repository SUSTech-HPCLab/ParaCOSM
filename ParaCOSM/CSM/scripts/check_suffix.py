"""Compare cached suffix counts with exhaustive, injective paths on uneven rows."""
import itertools
import os
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(root, exe, pattern, seed):
    # Only the new edge between layers 0 and 1 can anchor a match.
    # Repeated labels later in the path require keeping exclusions from
    # the prefix even when the prefix has no other edge into the suffix.
    rng = random.Random(seed)
    groups = []
    labels = []
    for label, width in enumerate([1, 3, 12, 11, 13, 10]):
        groups.append(range(len(labels), len(labels) + width))
        labels.extend([label] * width)
    pairs = {tuple(sorted(pair)) for pair in zip(pattern[1:], pattern[2:])}
    edges = [(u, v) for u, v in itertools.combinations(range(len(labels)), 2)
             if (labels[u], labels[v]) in pairs and rng.random() < .68]
    adj = [set() for _ in labels]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    def graph(ls, es):
        return (''.join(f'v {i} {label}\n' for i, label in enumerate(ls)) +
                ''.join(f'e {u} {v} 0\n' for u, v in es))

    def dfs(path):
        if len(path) == len(pattern):
            return 1
        return sum(dfs(path + [v]) for v in adj[path[-1]]
                   if v not in path and labels[v] == pattern[len(path)])

    (root/'q').write_text(graph(pattern, [(i, i+1) for i in range(len(pattern)-1)]))
    (root/'d').write_text(graph(labels, edges))
    (root/'u').write_text(graph([], [(0, 1), (2, 0), (0, 3), (3, 0)]))
    counts = [dfs([0, v]) for v in groups[1]]
    assert len(set(counts)) > 1 and min(counts) > 0
    for threads, cap in itertools.product((1, 16, 32), (min(counts)+17, 4294967295)):
        trace = root/'trace'
        trace.unlink(missing_ok=True)
        out = subprocess.check_output(
            [exe, '-q', root/'q', '-d', root/'d', '-u', root/'u', '-a', 'parallel_graphflow',
             '-m', 'safe_parallel', '-t', str(threads), '--max-results', str(cap),
             '--report-initial', '0', '--print-prep', '0', '--auto-tuning', '0'],
            env=dict(os.environ, PCSM_SAFE_TRACE=str(trace), PCSM_SAFE_VERIFY='1'),
            text=True, timeout=60)
        prefix = itertools.accumulate(min(cap, v) for v in counts)
        assert trace.read_text().splitlines() == [f'{i} {v} 0' for i, v in enumerate(prefix)], out
        assert f'Verified graph edges={len(edges)+3}' in out
        print('PASS', seed, threads, cap, *counts)


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        for n, pattern in enumerate(((0, 1, 2, 3, 4, 2, 5, 3),
                                     (0, 1, 2, 3, 2, 4, 5, 4),
                                     (0, 1, 3, 4, 5, 2, 3, 5))):
            run(Path(tmp), sys.argv[1], pattern, 800 + n)
