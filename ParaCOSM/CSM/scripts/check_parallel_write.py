"""Compare committed row labels and leaf counting against simple references."""
import os
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_safe_parallel import case


def coloured(root, exe, threads):
    # Three distinct edge labels on a triangle yield one mapping, or zero
    # if one label is missing. Force long merges and many reversed duplicates.
    n = 240
    rng = random.Random(18)
    initial = [(v, v + 1, v % 3) for v in range(0, n - 1, 2)]
    stream = [(0, v, v % 3) for v in range(1, n)]
    stream += [(a, b, rng.randrange(3)) for a in range(1, 24) for b in range(a + 1, n)]
    rng.shuffle(stream)
    stream += [(v, u, (label + 1) % 3) for u, v, label in stream[:100]]

    def vertices(k):
        return ''.join(f'v {i} 0\n' for i in range(k))

    def edges(seq):
        return ''.join(f'e {x} {y} {label}\n' for x, y, label in seq)

    adj = [{} for _ in range(n)]
    for u, v, label in initial:
        adj[u][v] = adj[v][u] = label
    expected = []
    total = 0
    for i, (u, v, label) in enumerate(stream):
        if v in adj[u]:
            continue
        total += sum(len({label, adj[u][w], adj[v][w]}) == 3
                     for w in adj[u].keys() & adj[v].keys())
        expected.append(f'{i} {total} 0')
        adj[u][v] = adj[v][u] = label
    assert total > 0
    (root/'q').write_text(vertices(3) + edges([(0, 1, 0), (1, 2, 1), (0, 2, 2)]))
    (root/'d').write_text(vertices(n) + edges(initial))
    (root/'u').write_text(edges(stream))
    trace = root/'trace'
    trace.unlink(missing_ok=True)
    log = subprocess.check_output(
        [exe, '-q', root/'q', '-d', root/'d', '-u', root/'u', '-a', 'parallel_graphflow',
         '-m', 'safe_parallel', '-t', str(threads), '--report-initial', '0',
         '--auto-tuning', '0', '--print-prep', '0'],
        text=True, timeout=60, env=dict(os.environ, PCSM_SAFE_TRACE=str(trace)))
    assert trace.read_text().splitlines() == expected, log
    assert f'Verified graph edges={len(initial) + len(expected)}' in log


if __name__ == '__main__':
    os.environ['PCSM_SAFE_VERIFY'] = '1'
    with TemporaryDirectory() as temp:
        root, exe = Path(temp), sys.argv[1]
        for t in (16, 32):
            coloured(root, exe, t)
        print('PASS 2 edge-labelled high fan-in graph checks')
        for seed in range(12):
            # Include repeated leaf labels, distinct leaf labels, and tails
            # with a second constraint. The reference enumerates injections.
            q = {(0, 1): 0, (1, 2): 0, (2, 3): 0, (2, 4): 0, (0, 5): 0}
            if seed % 3 == 0:
                q[1, 4] = 0
            qlabels = [0, 1, 2, 0, seed % 3, (seed // 3) % 3]
            case(root, exe, q, qlabels + [0, 1, 2], qlabels, 100 + 2 * seed, False, True)
        print('PASS 48 capped and uncapped comparisons with exhaustive leaf counts')
