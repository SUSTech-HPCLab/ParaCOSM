"""Closed-form dense cases with a single outer chunk and many DFS siblings."""
from math import comb, factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import itertools, os, re, subprocess, sys

def test(root, label, threads, limit, cap):
    n, k = 44, 5
    missing = [(0,1),(2,3),(4,5)]
    def edge(i,j): return f'e {i} {j} {label}\n'
    def graph(n, omit):
        return ''.join(f'v {v} 0\n' for v in range(n)) + ''.join(
            edge(*e) for e in itertools.combinations(range(n),2) if e not in omit)
    (root/'d').write_text(graph(n, missing))
    (root/'q').write_text(graph(k, []))
    stream = missing + [(1,0)]
    (root/'u').write_text(''.join(edge(*e) for e in stream))
    trace=root/'trace'
    trace.unlink(missing_ok=True)
    out=subprocess.check_output([sys.argv[1],'-q',root/'q','-d',root/'d','-u',root/'u',
        '-a','parallel_graphflow','-m','safe_parallel','-t',str(threads),'--max-results',str(cap),
        '--report-initial','0','--print-prep','0','--auto-tuning','0'],
        env=dict(os.environ,OMP_THREAD_LIMIT=str(limit),PCSM_SAFE_TRACE=str(trace),PCSM_SAFE_VERIFY='1'),
        text=True,timeout=45)
    rows=[]
    count=0
    for i in range(len(missing)):
        # A new clique contains the added pair and must avoid both ends
        # of every other missing pair. Each clique has k! mappings.
        left=len(missing)-1-i
        ways=sum((-1)**j*comb(left,j)*comb(n-2-2*j,k-2-2*j)
                 for j in range(min(left,(k-2)//2)+1))
        count+=min(cap,ways*factorial(k))
        rows.append(f'{i} {count} 0')
    assert trace.read_text().splitlines()==rows,(rows,trace.read_text(),out)
    assert f'Verified graph edges={comb(n,2)}' in out and 'active=1 ' in out,out
    stolen=int(re.search(r'stolen=(\d+)',out)[1])
    assert not stolen or limit>1
    print('PASS',label,threads,limit,cap,count,stolen,flush=True)
    return stolen

if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        taken=[test(Path(tmp),label,t,limit,cap)
               for label in [0,1] for t,limit in [(16,16),(32,32),(32,5),(32,1)]
               for cap in [1,51003,4294967295]]
        assert sum(taken)>0
