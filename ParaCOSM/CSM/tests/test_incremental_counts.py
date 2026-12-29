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
        for mode in ('single', 'batch3', 'batch_all', 'batch', 'batch2', 'queue', 'openmp', 'directory', 'bad_mode'):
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


def check_windows(exe, root, threads):
    # Only the last edge completes the query. Put it after the longest queue
    # tile and after many partly filled classification windows.
    base = "v 0 0\nv 1 1\nv 2 2\ne 0 1 0\ne 1 2 0\n"
    close = "e 0 2 0\n"
    (root / 'data').write_text(base)
    (root / 'query').write_text(base + close)
    (root / 'updates').write_text("e 0 1 1\n" * 10000 + close)
    for mode in ('queue', 'batch', 'batch2', 'openmp'):
        cmd = [exe, '-d', root / 'data', '-u', root / 'updates', '-q', root / 'query',
               '-a', 'parallel_symbi', '-m', mode, '-t', str(threads),
               '--report-initial', '0', '--auto-tuning', '0']
        p = subprocess.run(cmd, text=True, capture_output=True, timeout=20, check=True)
        for line in ('1 positive matches.', '1 unsafe updates.', '10001 edge updates.'):
            assert line in p.stdout.splitlines(), (mode, line, p.stdout)


if __name__ == '__main__':
    for threads in (16, 32):
        with TemporaryDirectory() as temp:
            check(sys.argv[1], Path(temp), threads)
            check_windows(sys.argv[1], Path(temp), threads)
