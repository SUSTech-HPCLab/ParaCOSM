"""Exercise injective leaf groups and long-row duplicate detection."""
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from check_safe_parallel import case

if __name__ == '__main__':
    os.environ['PCSM_SAFE_VERIFY'] = '1'
    with TemporaryDirectory() as directory:
        root = Path(directory)
        # Include three leaves sharing a label, siblings, overlapping sets
        # at distinct parents, and labels also occurring in the core.
        for i, edges in enumerate([
            [(0,1),(0,2),(0,3),(0,4),(0,5)],
            [(0,1),(0,2),(1,3),(1,4),(2,5),(2,6)],
            [(0,1),(0,2),(1,2),(0,3),(1,4),(2,5),(2,6)],
            [(0,1),(1,2),(1,3),(0,4),(4,5),(0,6)],
        ]):
            query = {edge: 0 for edge in edges}
            n = 1 + max(max(e) for e in edges)
            for j, labels in enumerate([[0,1,2,0,0,0,1], [1,2,1,0,0,1,1], [1,0,2,3,3,3,3]]):
                qlabels = labels[:n]
                case(root, sys.argv[1], query, qlabels + [0, 1], qlabels,
                     200 + 6*i + 2*j, False, True)
        print('PASS 48 capped and uncapped leaf group comparisons')
