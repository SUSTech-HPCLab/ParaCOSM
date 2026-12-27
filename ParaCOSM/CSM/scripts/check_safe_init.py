"""Exercise initialization with and without a full-size OpenMP team."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(folder, name, stream, label, limit):
    nv = 300
    def vertices(n):
        return ''.join(f'v {i} {label}\n' for i in range(n))
    def edges(es):
        return ''.join(f'e {a} {b} 0\n' for a, b in es)
    (folder/'q').write_text(vertices(3)+edges([(0,1),(1,2),(2,0)]))
    initial = [(1,2),(2,3),(3,4)]
    (folder/'d').write_text(vertices(nv)+edges(initial))
    (folder/'u').write_text(edges(stream))
    adj = [set() for _ in range(nv)]
    for x,y in initial:
        adj[x].add(y)
        adj[y].add(x)
    expected = []
    total = 0
    for i, (x,y) in enumerate(stream):
        if y in adj[x]:
            continue
        total += 6 * len(adj[x] & adj[y])
        expected.append(f'{i} {total} 0')
        adj[x].add(y)
        adj[y].add(x)
    trace = folder/'trace'
    trace.unlink(missing_ok=True)
    out = subprocess.check_output(
        [sys.argv[1],'-q',folder/'q','-d',folder/'d','-u',folder/'u',
         '-a','parallel_graphflow','-m','safe_parallel','-t','32',
         '--report-initial','0','--print-prep','0','--auto-tuning','0'],
        env=dict(os.environ,OMP_THREAD_LIMIT=str(limit),OMP_WAIT_POLICY='PASSIVE',
                 PCSM_SAFE_TRACE=str(trace),PCSM_SAFE_VERIFY='1'),text=True,timeout=60)
    assert trace.read_text().splitlines() == expected,(name,limit,out)
    assert f'Verified graph edges={len(initial)+len(expected)}' in out
    assert f'{total} positive matches.' in out.splitlines()
    print('PASS',name,limit,len(expected),total)


with tempfile.TemporaryDirectory() as temp:
    root = Path(temp)
    hub = [(0,i) for i in range(1,300)]
    unique = [(x,y) for x in range(150) for y in range(150,300)][:20000]
    for limit in (1,3,17,25,32):
        check(root,'filtered',[(2,1),(2,3),(4,3)],0,limit)
        check(root,'hub',hub,0,limit)
        check(root,'late_duplicate',hub+[(1,0),(0,2)],0,limit)
        check(root,'reversed',hub[:40]+[(4,0),(0,5),(6,0)],18,limit)
        check(root,'sparse_labels',hub[:50],7,limit)
        check(root,'multi_band',unique+[(1,2),(2,1),(3,4)],0,limit)
