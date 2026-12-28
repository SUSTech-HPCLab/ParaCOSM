"""Exercise static negative tests, collisions, dynamic exclusions and saturation."""
from pathlib import Path
import os
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(root, exe, cpus, n, collision, dynamic, cap):
    # A path with a single viable interior. The left leaf cannot use
    # vertex 5. Vertex 21 collides with 5 in the 16-bit filter.
    query = [0, 1, 2, 3, 4, 0, 1, 5]
    edges = [(1, 2), (3, 4), (4, 5), (5, 6), (6, 7)]
    leaves = [0] + [i for i in range(8, n*2+16) if i % 16 != 5][:n-1]
    if collision:
        leaves[-1] = 21
    assert len(set(leaves)) == n
    edges += [(1, x) for x in leaves]
    updates = [(1, 5), (1, 8 + 2*n + 10)] if dynamic else []
    first = 2*n + 32
    # Disconnected edges exceed the amortization threshold. None can
    # occur in an embedding of the connected eight-vertex query.
    updates += [(first+2*i, first+2*i+1) for i in range(16384)]
    labels = query + [0]*(first-len(query)) + [2, 3]*16384
    # Leave an unreferenced hole in the vertex ID space.
    labels[first-1] = None
    updates += [(2, 3), (3, 2)]

    def graph(ls, es):
        return ''.join(f'v {v} {l}\n' for v, l in enumerate(ls) if l is not None) + ''.join(
            f'e {u} {v} 0\n' for u, v in es)

    (root/'q').write_text(graph(query, [(i, i+1) for i in range(7)]))
    (root/'d').write_text(graph(labels, edges))
    (root/'u').write_text(graph([], updates))
    trace = root/'trace'
    env = dict(os.environ, PCSM_SAFE_VERIFY='1', PCSM_SAFE_TRACE=str(trace),
               OMP_DYNAMIC='FALSE', OMP_PROC_BIND='true', GOMP_CPU_AFFINITY=' '.join(map(str, cpus)))
    env.pop('OMP_PLACES', None)
    out = subprocess.check_output([exe, '-q', root/'q', '-d', root/'d', '-u', root/'u',
        '-a', 'parallel_graphflow', '-m', 'safe_parallel', '-t', str(len(cpus)),
        '--max-results', str(cap), '--report-initial', '0', '--auto-tuning', '0',
        '--print-prep', '0'], env=env, text=True, timeout=60)
    fields = dict(re.findall(r'(\w+)=(\d+)', out))
    expected = min(cap, n+int(dynamic))
    lines = trace.read_text().splitlines()
    assert len(lines) == len(updates)-1
    assert all(line == f'{i} 0 0' for i, line in enumerate(lines[:-1]))
    assert lines[-1] == f'{len(lines)-1} {expected} 0', (lines[-1], expected, out)
    assert f'Verified graph edges={len(edges)+len(lines)}' in out
    domains = int(fields['domains'])
    assert int(fields['replica_bytes']) == domains*len(labels)*4, out
    print('PASS', domains, n, int(collision), int(dynamic), cap, expected, flush=True)


if __name__ == '__main__':
    nodes = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        node = next(Path(f'/sys/devices/system/cpu/cpu{cpu}').glob('node*'), None)
        nodes.setdefault(node.name if node else 'node0', []).append(cpu)
    parts = list(nodes.values())
    with TemporaryDirectory() as tmp:
        for group in (parts[:1], parts[:2]):
            cpus = [c for part in group for c in part[:8]]
            for n, collision, dynamic in ((4, False, True), (4, True, False), (65535, False, True)):
                for cap in (2, 4294967295):
                    run(Path(tmp), sys.argv[1], cpus, n, collision, dynamic, cap)
