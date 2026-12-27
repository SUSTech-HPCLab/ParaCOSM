"""Exact layered path counts, with repeated anchors and a single outer chunk."""
import os
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def run(root, exe, edge_label, limit, cap):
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
        env=dict(os.environ, OMP_THREAD_LIMIT=str(limit), PCSM_SAFE_TRACE=str(trace),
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


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        for label in (0, 1):
            for limit in (1, 5, 16, 32):
                for cap in (1000003, 4294967295):
                    run(Path(tmp), sys.argv[1], label, limit, cap)
