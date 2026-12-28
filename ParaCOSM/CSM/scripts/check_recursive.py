"""Exact layered path counts, with repeated anchors and a single outer chunk."""
import os
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def run(root, exe, edge_label, limit, cap, env=None):
    # Each layer has a distinct vertex label. One vertex per layer is
    # selected. The second insertion doubles the choices at the first hop.
    sizes = [1, 2, 26, 26, 26, 26, 26]
    layers = [range(sum(sizes[:i]), sum(sizes[:i+1])) for i in range(len(sizes))]

    def edge(u, v):
        return f'e {u} {v} {edge_label}\n'

    vertices = ''.join(f'v {v} {i}\n' for i, layer in enumerate(layers) for v in layer)
    arcs = [edge(u, v) for i in range(1, len(layers)-1)
            for u in layers[i] for v in layers[i+1]]
    (root/'d').write_text(vertices + ''.join(arcs))
    (root/'q').write_text(''.join(f'v {i} {i}\n' for i in range(len(layers))) +
                          ''.join(edge(i, i+1) for i in range(len(layers)-1)))
    (root/'u').write_text(edge(0, 1) + edge(0, 2) + edge(2, 0))
    trace = root/'trace'
    trace.unlink(missing_ok=True)
    out = subprocess.check_output(
        [exe, '-q', root/'q', '-d', root/'d', '-u', root/'u', '-a', 'parallel_graphflow',
         '-m', 'safe_parallel', '-t', '32', '--max-results', str(cap),
         '--report-initial', '0', '--print-prep', '0', '--auto-tuning', '0'],
        env=dict(os.environ if env is None else env, OMP_THREAD_LIMIT=str(limit), PCSM_SAFE_TRACE=str(trace),
                 PCSM_SAFE_VERIFY='1'), text=True, timeout=60)
    delta = min(cap, 26**5)
    assert trace.read_text().splitlines() == [f'0 {delta} 0', f'1 {2*delta} 0'], out
    assert f'Verified graph edges={len(arcs)+2}' in out and 'active=1 ' in out
    fields = dict(re.findall(r'(\w+)=(\d+)', out))
    level, nested, relayed = (int(fields[k]) for k in ('max_level', 'nested', 'relayed'))
    assert 0 <= relayed <= nested <= int(fields['shared'])
    assert (level >= 2) == (nested > 0)
    assert limit > 1 or level == 0
    print('PASS', edge_label, limit, cap, level, nested, relayed)
    return fields


def check_placement(root, exe):
    # Linux with libgomp. Discover allowed CPUs instead of assuming that CPU
    # numbers are contiguous or that the allowed nodes start at zero.
    if not hasattr(os, 'sched_getaffinity'):
        print('SKIP no CPU affinity API')
        return
    allowed = os.sched_getaffinity(0)
    groups = []
    for node in sorted(Path('/sys/devices/system/node').glob('node[0-9]*')):
        cpus = sorted(int(p.name[3:]) for p in node.glob('cpu[0-9]*') if p.name[3:].isdigit())
        cpus = [cpu for cpu in cpus if cpu in allowed]
        if len(cpus) >= 3:
            groups.append(cpus)
    if len(groups) < 2:
        print('SKIP need three allowed CPUs on each of two NUMA nodes')
        return
    a, b = groups[:2]
    interleaved = [a[0], b[0], a[1], b[1], a[2]]
    for cpus, bind, limit, expected in [
        (interleaved, False, 5, 1),
        (interleaved, True, 1, 1),
        (a[:3], True, 3, 1),
        (interleaved, True, 5, 2),
        (a[:3] + b[:1], True, 4, 2),
    ]:
        env = dict(os.environ, OMP_DYNAMIC='FALSE', OMP_PROC_BIND=str(bind).upper())
        env.pop('GOMP_CPU_AFFINITY', None)
        env.pop('OMP_PLACES', None)
        if bind:
            env['OMP_PLACES'] = ','.join('{%d}' % cpu for cpu in cpus)
        for cap in (1000003, 4294967295):
            stats = run(root, exe, 1, limit, cap, env)
            assert int(stats['domains']) == expected, (cpus, bind, limit, stats)
            assert stats['remote_borrows'] == stats['remote_candidates'] == '0', stats
        print('PASS placement', cpus, bind, limit, expected)


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        if '--numa' in sys.argv[2:]:
            check_placement(Path(tmp), sys.argv[1])
            sys.exit(0)
        for label in (0, 1):
            for limit in (1, 5, 16, 32):
                for cap in (1000003, 4294967295):
                    run(Path(tmp), sys.argv[1], label, limit, cap)
