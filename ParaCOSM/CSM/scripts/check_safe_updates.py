"""Verify ordered GraphFlow execution using a small independent prefix oracle."""
import itertools
import os
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(exe, root, n, seed, threads, cap, cycle=False):
    rng = random.Random(seed)
    qlabels = [rng.randrange(3) for _ in range(n)]
    if cycle:
        # Repeat vertex labels on opposite sides of the join. Bound the
        # exhaustive oracle cost by using exactly four pairs of labels.
        qlabels = [0, 1, 2, 3] * 2
        rng.shuffle(qlabels)
    labels = qlabels + ([0, 1] if cycle else [0, 1, 2])
    q = {(i, i+1): rng.randrange(2) for i in range(n-1)}
    q[0, n-1] = 1
    if n > 4 and seed % 2:
        q[1, n-2] = 0
    if cycle:
        q = {(i, i+1): 0 for i in range(n-1)}
        q[0, n-1] = 0
    graph = dict(q)
    for i, j in itertools.combinations(range(len(labels)), 2):
        if rng.random() < 0.45:
            graph.setdefault((i,j), 0 if cycle else rng.randrange(2))
    stream = list(graph.items())
    rng.shuffle(stream)
    cut = len(stream)//4
    initial, stream = stream[:cut], stream[cut:]
    def vertices(ls):
        return ''.join(f'v {i} {label}\n' for i, label in enumerate(ls))
    def edges(es):
        return ''.join(f'e {i} {j} {label}\n' for (i,j), label in es)
    (root/'q').write_text(vertices(qlabels)+edges(q.items()))
    (root/'d').write_text(vertices(labels)+edges(initial))
    (root/'u').write_text(edges(stream))
    # Re-evaluate the entire current graph after each insertion, irrespective
    # of whether the incremental matcher thinks that insertion is safe.
    choices = [[v for v, label in enumerate(labels) if label == wanted] for wanted in qlabels]
    mappings = [m for m in itertools.product(*choices) if len(set(m)) == n]
    state = dict(initial)
    def total():
        return sum(all(state.get(tuple(sorted((m[i], m[j])))) == label
                       for (i,j), label in q.items()) for m in mappings)
    def key(ls, i, j, label):
        return min(ls[i], ls[j]), max(ls[i], ls[j]), label
    relevant = {key(qlabels,i,j,l) for (i,j),l in q.items()}
    prev, count = total(), 0
    expected = []
    for k, ((i,j), label) in enumerate(stream):
        state[i,j] = label
        val = total()
        count += min(cap, val-prev)
        prev = val
        if key(labels,i,j,label) in relevant:
            expected.append(f'{k} {count} 0')
    for mode in ('safe_tf','safe_omp','safe_tf_rescan','safe_omp_rescan'):
        trace = root/'trace'
        trace.unlink(missing_ok=True)
        result = subprocess.check_output([exe, '-q',root/'q','-d',root/'d','-u',root/'u',
            '-a','parallel_graphflow','-t',str(threads),'-m',mode,'--max-results',str(cap),
            '--report-initial','0','--auto-tuning','0','--print-prep','0'],
            env=dict(os.environ, PCSM_SAFE_TRACE=str(trace), PCSM_SAFE_THRESHOLD='1'),
            text=True, timeout=30)
        if cycle and ('cycles=' not in result or 'cycles=0 ' in result):
            raise AssertionError(('eight-cycle path not exercised', result))
        if trace.read_text().splitlines() != expected or f'{count} positive matches.' not in result.splitlines():
            raise AssertionError((mode,n,seed,threads,cap,expected,trace.read_text(),result))


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        for t in (16,32):
            for n in (3,5,6,8):
                for cap in (1, 4294967295):
                    check(sys.argv[1],Path(tmp),n,570+n,t,cap)
            for seed in (901, 902, 903, 904):
                for cap in (1, 4294967295):
                    check(sys.argv[1],Path(tmp),8,seed,t,cap,cycle=True)
    print('PASS 128 comparisons with exhaustive, per-insertion counts')
