"""Compare closed paths and label pruning with exhaustive injective enumeration."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from check_safe_parallel import case


if __name__ == '__main__':
    os.environ['PCSM_SAFE_VERIFY'] = '1'
    count = 0
    with TemporaryDirectory() as directory:
        root = Path(directory)
        # Two cycles meeting at a vertex, sharing an edge, and joined
        # with a bridge. Reuse labels on both sides of the separator.
        for length in range(3, 9):
            n = length + 3
            ring = [0] + list(range(3, n))
            edges = [(0, 1), (1, 2), (0, 2)] + list(zip(ring, ring[1:] + ring[:1]))
            q = {tuple(sorted(edge)): 0 for edge in edges}
            labels = [i % (n - 2) for i in range(n)]
            case(root, sys.argv[1], q, labels + [0, 1], labels, 400 + 2*length, False, True)
            count += 4
        for i, edges in enumerate([
            [(0,1),(1,2),(0,2),(1,3),(3,4),(4,5),(0,5)],
            [(0,1),(1,2),(0,2),(2,3),(3,4),(4,5),(3,5)],
            [(0,1),(1,2),(0,2),(1,3),(0,3),(1,4),(0,4),(1,5),(2,5)],
            [(0,1),(1,2),(2,3),(0,3),(0,4),(4,5),(5,6),(0,6),(0,7)],
        ]):
            n = max(max(e) for e in edges) + 1
            for index, labels in enumerate([[j % 3 for j in range(n)], [15, 2, 1, 15, 2, 3, 1, 3][:n],
                                            [17, 2, 1, 17, 2, 3, 1, 3][:n]]):
                q = {edge: 0 for edge in edges}
                case(root, sys.argv[1], q, labels + [0, 1], labels, 500 + 6*i + 2*index, False, True)
                count += 4
    print('PASS', count, 'multi-cycle prefix, duplicate, and cap comparisons')
