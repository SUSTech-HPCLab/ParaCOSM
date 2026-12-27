"""Compare terminal degree and short exclusion paths with exhaustive prefix counts."""
import os
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

from check_safe_parallel import case


def run(root, exe, seed):
    rng = random.Random(seed)
    n = rng.randrange(6, 9)
    edges = {(i, i + 1) for i in range(n - 1)}
    if seed % 3 == 1:
        edges.add((0, 2))
    if seed % 3 == 2:
        edges.remove((0, 1))
        edges.add((0, n - 3))
    labels = [i % 4 for i in range(n)]
    rng.shuffle(labels)
    # Exclude a required neighbour or two other bound vertices.
    if seed % 2:
        labels[-1] = labels[-3]
    else:
        labels[0] = labels[2] = labels[-1]
        for i in range(1, n - 1):
            if i != 2 and labels[i] == labels[-1]:
                labels[i] = (labels[-1] + 1) % 4
    case(root, exe, {e: 0 for e in sorted(edges)}, labels + [labels[-1], labels[-2]],
         labels, 2 * seed, False, True)


if __name__ == '__main__':
    os.environ['PCSM_SAFE_VERIFY'] = '1'
    os.environ['OMP_WAIT_POLICY'] = 'PASSIVE'
    with TemporaryDirectory() as folder:
        for seed in range(2000, 2048):
            run(Path(folder), sys.argv[1], seed)
            print('PASS', seed, flush=True)
