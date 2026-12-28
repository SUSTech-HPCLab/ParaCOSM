"""Validate parallel prefix handling across multiple partition boundaries."""
import os
import random
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

def check(base, n, threads, cap):
    rng = random.Random(2026)
    v = 330
    pairs = [(a,b) for b in range(v) for a in range(b)]
    rng.shuffle(pairs)
    adj = [set() for _ in range(v)]
    initial = pairs[:800]
    stream = pairs[800:800+n]
    for a,b in initial:
        adj[a].add(b)
        adj[b].add(a)
    # Include duplicate and reversed edges without changing the selected count.
    stream[8190:8190] = [initial[0], stream[13][::-1]]
    stream.extend([stream[0], initial[-1][::-1]])
    expected = []
    total = 0
    for i, (a,b) in enumerate(stream):
        if b in adj[a]:
            continue
        total += min(6 * len(adj[a] & adj[b]),cap)
        expected.append(f'{i} {total} 0')
        adj[a].add(b)
        adj[b].add(a)
    def vertices(k):
        return ''.join(f'v {j} 0\n' for j in range(k))
    def edges(es):
        return ''.join(f'e {a} {b} 0\n' for a,b in es)
    (base/'q').write_text(vertices(3)+edges([(0,1),(0,2),(1,2)]))
    (base/'d').write_text(vertices(v)+edges(initial))
    (base/'u').write_text(edges(stream))
    trace=base/'trace'
    trace.unlink(missing_ok=True)
    log = subprocess.check_output([sys.argv[1],'-q',base/'q','-d',base/'d','-u',base/'u',
          '-a','parallel_graphflow','-m','safe_parallel','-t',str(threads),
          '--max-results',str(cap),'--report-initial','0','--print-prep','0','--auto-tuning','0'],
          env=dict(os.environ,PCSM_SAFE_TRACE=str(trace)),text=True,timeout=60)
    assert trace.read_text().splitlines()==expected,(n,threads,cap,log)
    assert f'{total} positive matches.' in log.splitlines()
    print('PASS',n,threads,cap,total)

with TemporaryDirectory() as directory:
    for n in [8191,8192,8193,40133]:
        for t in [16,32]:
            for limit in (7,4294967295):
                check(Path(directory),n,t,limit)
