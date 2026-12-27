"""Check exact insertion prefixes across bands, repeated labels and leaf exclusions."""

from itertools import combinations, permutations, product
import os
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


def vertices(labels):
    return ''.join(f'v {i} {label}\n' for i, label in enumerate(labels))


def edges(pairs):
    return ''.join(f'e {a} {b} 0\n' for a, b in pairs)


def exercise(root, exe, labels, query, data, copies, seed):
    # Each component follows the same edge permutation, interleaved across
    # components. Enumerate injective maps on one component. Its last required
    # edge determines the exact insertion at which a map becomes visible.
    rng = random.Random(seed)
    stride = len(data)
    pairs = list(combinations(range(stride), 2))
    rng.shuffle(pairs)
    relevant = {tuple(sorted((labels[i], labels[j]))) for i, j in query}
    ranks = {edge: j for j, edge in enumerate(pairs)}
    count = [0] * len(pairs)
    choices = [[i for i, l in enumerate(data) if l == label] for label in labels]
    maps = permutations(range(stride), len(labels)) if len(set(data)) == 1 else product(*choices)
    for m in maps:
        if len(set(m)) == len(m):
            count[max(ranks[tuple(sorted((m[a], m[b])))] for a, b in query)] += 1

    initial, updates, changes = [], [], []
    order = list(range(copies))
    for j, (a, b) in enumerate(pairs):
        rng.shuffle(order)
        for part in order:
            edge = part * stride + a, part * stride + b
            if j < len(pairs) // 2:
                initial.append(edge)
            else:
                if len(changes) in (8191, 8192, 16384) and updates:
                    updates.append(updates[-1][::-1])
                if tuple(sorted((data[a], data[b]))) in relevant:
                    changes.append((len(updates), count[j]))
                updates.append(edge if part % 2 else edge[::-1])
    assert sum(n for _, n in changes)
    (root / 'q').write_text(vertices(labels) + edges(query))
    (root / 'd').write_text(vertices(data * copies) + edges(initial))
    (root / 'u').write_text(edges(updates))
    for threads, limit in ((16, 16), (32, 32), (32, 5), (32, 1)):
        for cap in (137, 4294967295):
            trace = root / 'trace'
            trace.unlink(missing_ok=True)
            log = subprocess.check_output(
                [exe, '-q', root / 'q', '-d', root / 'd', '-u', root / 'u',
                 '-a', 'parallel_graphflow', '-m', 'safe_parallel', '-t', str(threads),
                 '--max-results', str(cap), '--report-initial', '0',
                 '--auto-tuning', '0', '--print-prep', '0'],
                text=True, timeout=90, env=dict(os.environ, PCSM_SAFE_TRACE=str(trace),
                                                PCSM_SAFE_VERIFY='1', OMP_THREAD_LIMIT=str(limit)))
            expected, total = [], 0
            for pos, n in changes:
                total += min(n, cap)
                expected.append(f'{pos} {total} 0')
            assert trace.read_text().splitlines() == expected, log
            assert f'Verified graph edges={len(initial) + len(changes)}' in log, log
            assert f'{total} positive matches.' in log.splitlines()
            print('PASS', seed, threads, limit, cap, len(changes), total, flush=True)


if __name__ == '__main__':
    with TemporaryDirectory() as folder:
        # Mixed static and inserted neighbours, shared parents, partial final chunk.
        exercise(Path(folder), sys.argv[1], [0] * 6,
                 [(0, 1), (1, 2), (0, 2), (0, 3), (1, 4), (2, 5)], [0] * 10, 751, 701)
        arms = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]
        # A same-label sibling is a known neighbour. A closing edge or a new
        # same-label conflict in the remainder prevents independent counting.
        for seed, extra, last in [(702, [], 4), (703, [(1, 5)], 4), (704, [], 1)]:
            data = [0] + [1] * 14 + [2] * 7 + [3] * 3 + [4] * 2
            if not extra and last == 4:
                data = [0] + [1] * 144 + [2] * 4 + [3] * 2 + [4]
            exercise(Path(folder), sys.argv[1], [0, 1, 2, 1, 3, 2, last], arms + extra, data, 3, seed)
