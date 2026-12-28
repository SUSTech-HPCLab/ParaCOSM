"""Check edge labels when an anchor expands to two successive query vertices."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(exe):
    with TemporaryDirectory() as temp:
        root = Path(temp)
        vertices = ''.join(f'v {i} {i}\n' for i in range(6))
        q = ''.join(f'v {i} {i}\n' for i in range(4))
        (root/'q').write_text(q + 'e 0 1 5\ne 1 2 6\ne 2 3 7\n')
        for reverse in (False, True):
            for label, expected in ((7, 1), (6, 0)):
                (root/'g').write_text(vertices + f'e 1 2 6\ne 2 3 {label}\n')
                (root/'u').write_text(('e 1 0 5\n' if reverse else 'e 0 1 5\n') + 'e 4 5 20\n')
                for mode in ('batch3', 'openmp', 'safe_parallel'):
                    cmd = [exe, '-d', root/'g', '-u', root/'u', '-q', root/'q', '-a', 'parallel_graphflow',
                           '-m', mode, '-t', '16', '--auto-tuning', '0', '--report-initial', '0']
                    out = subprocess.check_output(cmd, text=True, timeout=30,
                                                  env=dict(os.environ, OMP_WAIT_POLICY='PASSIVE'))
                    assert f'{expected} positive matches.' in out.splitlines(), (mode, reverse, label, out)
                    assert '2 edge updates.' in out.splitlines(), (mode, reverse, label, out)
    print('12 labelled path and partial-window checks passed')


if __name__ == '__main__':
    check(sys.argv[1])
