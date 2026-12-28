"""Exercise repeated-label leaves and two-parent closures on shuffled insertions."""
from pathlib import Path
import os
import random
import sys
from tempfile import TemporaryDirectory

from check_safe_parallel import case


def run(root, exe, seed):
    rng = random.Random(seed)
    n = rng.randrange(5, 9)
    labels = [i % 3 for i in range(n)]
    rng.shuffle(labels)
    # Include a triangle, vary the other back edges, and leave the last
    # vertex attached to a parent with a known same-label neighbour.
    edges = {(0, 1), (0, 2), (1, 2)}
    for v in range(3, n - 1):
        edges.add((rng.randrange(v), v))
        if rng.randrange(2):
            edges.add((rng.randrange(v), v))
    parent, prior = rng.choice(sorted(edges))
    labels[-1] = labels[prior]
    edges.add((parent, n - 1))
    case(root, exe, {edge: 0 for edge in sorted(edges)}, labels + [0, 1], labels,
         2 * seed, False, True)


if __name__ == '__main__':
    os.environ['PCSM_SAFE_VERIFY'] = '1'
    os.environ['OMP_WAIT_POLICY'] = 'PASSIVE'
    with TemporaryDirectory() as folder:
        for seed in range(1000, 1032):
            run(Path(folder), sys.argv[1], seed)
            print('PASS', seed, flush=True)
