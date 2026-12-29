"""Incremental means each new embedding is emitted at its first complete prefix."""
import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def check(exe, root, threads):
    queries = root / 'queries'
    queries.mkdir()
    vertices = "v 0 0\nv 1 1\nv 2 2\n"
    ab, bc, ac = "e 0 1 0\n", "e 1 2 0\n", "e 0 2 0\n"
    (queries / 'triangle').write_text(vertices + ab + bc + ac)
    fixtures = [
        (ab+bc, ac, 1), (ab, bc+ac, 1), (ab+bc, ac+'e 2 0 0\n', 1),
        (ab+bc, 'e 0 2 1\n', 0), (ab+'e 1 2 1\n', ac, 0),
        (ab+bc+ac, ac, 0),
    ]
    for algo in ('graphflow', 'turboflux', 'symbi', 'calig', 'newsp'):
        for mode in ('single', 'batch3', 'batch_all', 'directory', 'bad_mode'):
            for i, (base, stream, expected) in enumerate(fixtures):
                if i and mode in ('directory', 'bad_mode'):
                    break
                (root/'data').write_text(vertices+base)
                (root/'updates').write_text(stream)
                output = root / f'{algo}.csv'
                query = (['--query-dir', queries, '--csv-out', output] if mode == 'directory'
                         else ['-q', queries/'triangle'])
                cmd = [exe, '-d', root/'data', '-u', root/'updates', '-a', 'parallel_'+algo,
                       '-m', 'batch3' if mode == 'directory' else mode, '-t', str(threads),
                       '--report-initial', '0', '--auto-tuning', '0', *query]
                p = subprocess.run(cmd, text=True, capture_output=True, timeout=20,
                                   env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
                unsupported = algo == 'newsp' or mode == 'bad_mode'
                detail = (algo, mode, i, p.returncode, p.stdout, p.stderr)
                assert p.returncode == (2 if unsupported else 0), detail
                if unsupported:
                    assert 'UNSUPPORTED' in p.stderr, detail
                if mode == 'directory':
                    with output.open() as f:
                        rows = list(csv.reader(f))
                    assert len(rows) == 1 and rows[0][2] == (
                        'UNSUPPORTED' if unsupported else str(expected)), (detail, rows)
                elif not unsupported:
                    assert f'{expected} positive matches.' in p.stdout.splitlines(), detail


if __name__ == '__main__':
    for threads in (16, 32):
        with TemporaryDirectory() as temp:
            check(sys.argv[1], Path(temp), threads)
