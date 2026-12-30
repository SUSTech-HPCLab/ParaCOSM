"""Compare safe_parallel against exhaustive prefix counts on small simple graphs."""
import itertools
import os
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


def case(root, exe, query, labels, qlabels, seed, cycle, duplicates=False,
         algorithm='parallel_graphflow'):
    rng = random.Random(seed)
    graph = dict(query)
    for i, j in itertools.combinations(range(len(labels)), 2):
        if rng.random() < 0.76:
            graph.setdefault((i, j), rng.randrange(2) if seed % 2 and not cycle else 0)
    stream = list(graph.items())
    rng.shuffle(stream)
    cut = len(stream) // 5
    initial, stream = stream[:cut], stream[cut:]
    if duplicates:
        stream += [((j, i), l) for (i, j), l in initial + stream[:5]]

    def vertices(ls):
        return ''.join(f'v {v} {l}\n' for v, l in enumerate(ls))

    def edges(es):
        return ''.join(f'e {i} {j} {l}\n' for (i, j), l in es)

    (root/'q').write_text(vertices(qlabels) + edges(query.items()))
    (root/'d').write_text(vertices(labels) + edges(initial))
    (root/'u').write_text(edges(stream))
    candidates = [[i for i, l in enumerate(labels) if l == want] for want in qlabels]
    mappings = [m for m in itertools.product(*candidates) if len(set(m)) == len(m)]
    state = dict(initial)

    def total():
        return sum(all(state.get(tuple(sorted((m[i], m[j])))) == l
                       for (i, j), l in query.items()) for m in mappings)

    relevant = {(tuple(sorted((qlabels[i], qlabels[j]))), l) for (i, j), l in query.items()}
    prev = total()
    changes = []
    for pos, ((i, j), l) in enumerate(stream):
        key = tuple(sorted((i, j)))
        if key in state:
            continue
        state[key] = l
        now = total()
        if (tuple(sorted((labels[i], labels[j]))), l) in relevant:
            changes.append((pos, now - prev))
        else:
            assert now == prev
        prev = now
    for threads, cap in itertools.product((16, 32), (1, 4294967295)):
        expected, count = [], 0
        for pos, delta in changes:
            count += min(delta, cap)
            expected.append(f'{pos} {count} 0')
        trace = root/'trace'
        trace.unlink(missing_ok=True)
        log = subprocess.check_output(
            [exe, '-q', root/'q', '-d', root/'d', '-u', root/'u', '-a', algorithm,
             '-m', 'safe_parallel', '-t', str(threads), '--max-results', str(cap),
             '--report-initial', '0', '--auto-tuning', '0', '--print-prep', '0'],
            text=True, timeout=30, env=dict(os.environ, PCSM_SAFE_TRACE=str(trace)))
        if algorithm != 'parallel_graphflow' and changes:
            shape = {'parallel_turboflux': 'tree', 'parallel_symbi': 'dag',
                     'parallel_newsp': 'cover', 'parallel_calig': 'local'}[algorithm]
            layout = os.environ.get('PCSM_SAFE_DCS', 'cost' if shape in ('cover', 'local') else 'byte')
            assert f'Index shape={shape} columns={layout} ' in log, log
        assert trace.read_text().splitlines() == expected, (seed, threads, cap, log)
        assert f'{count} positive matches.' in log.splitlines()
        assert 'algorithm=' + ('cycle' if cycle else 'dfs') in log


if __name__ == '__main__':
    algorithm = sys.argv[2] if len(sys.argv) > 2 else 'parallel_graphflow'
    with TemporaryDirectory() as tmp:
        root, exe = Path(tmp), sys.argv[1]
        for n in range(5, 11):
            q = {(i, i+1): 0 for i in range(n-1)}
            q[0, n-1] = 0
            qlabels = [i // 2 for i in range(n)]
            case(root, exe, q, qlabels+[0, 1], qlabels, n, True, algorithm=algorithm)
        for seed in range(8):
            n = 4 + seed % 4
            q = {(i, i+1): seed % 2 for i in range(n-1)}
            if seed >= 4:
                q[0, 2] = 0
                q[0, n-1] = 0
            qlabels = [i % 3 for i in range(n)]
            case(root, exe, q, qlabels+[0, 1, 2, 20 if seed == 7 else 1], qlabels, seed, False, True, algorithm)
        # Multiple chunks, many shared endpoints, one leaf, reversed duplicates.
        case(root, exe, {(0, 1): 0, (1, 2): 0}, [0]*22, [0]*3, 42, False, True, algorithm)

        # Cross a 64-bit column boundary with an incomplete final word.
        if algorithm != 'parallel_graphflow':
            case(root, exe, {(0, 1): 0, (1, 2): 0}, [0, 1, 2] + [3]*61 + [0, 1, 2],
                 [0, 1, 2], 52, False, True, algorithm)
    checks = 60 if algorithm == "parallel_graphflow" else 64
    print(f'PASS {checks} parallel checks against exhaustive prefix counts')
