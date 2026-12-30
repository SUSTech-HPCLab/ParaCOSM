"""Run complete insertion streams on disjoint pairs of 24-core NUMA nodes."""
import argparse
import concurrent.futures
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess
import time


def digest_sort(path):
    return hashlib.sha256(path.encode()).digest()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(node, row, algorithm, t, rep, resident, version):
    folder, exe, binary = version
    output = folder / f"{row['ds']}-{row['size']}-{row['rank']}-{algorithm}-{t}-{rep}.json"
    query = opts.data / row['path']
    assert digest(query) == row['sha256']
    record = dict(row, algorithm=algorithm, threads=t, rep=rep, node=node,
                  binary=binary, resident=opts.resident, mode=opts.mode, limit=opts.limit, cap=opts.seconds)
    if getattr(opts, 'layout_pair', False):
        record['layout'] = 'bits' if folder == opts.compare[1] else 'byte'
    if getattr(opts, 'layouts', None):
        record['layout'] = opts.layouts[folder]
    if output.exists():
        prior = json.loads(output.read_text())
        assert all(prior[k] == v for k, v in record.items())
        return
    cpus = [str((node + i // 16) * 48 + 2 * (i % 16)) for i in range(32 if opts.resident else t)]
    if getattr(opts, 'spare', False):
        cpus = [str((node + i // 8) * 48 + 32 + 2 * (i % 8)) for i in range(t)]
    env = {k: v for k, v in os.environ.items() if not k.startswith(('OMP_', 'GOMP_', 'PCSM_'))}
    env.update(OMP_NUM_THREADS=str(t), OMP_DYNAMIC='FALSE', OMP_PROC_BIND='true',
               GOMP_CPU_AFFINITY=' '.join(cpus))
    if 'layout' in record:
        env['PCSM_SAFE_DCS'] = record['layout']
    cmd = ['taskset', '-c', ','.join(cpus), exe.resolve(),
           opts.data / 'exp' / (row['ds'] + '.bin'), query,
           str(t), str(opts.limit), str(opts.seconds), opts.mode, algorithm]
    begin = time.monotonic()
    try:
        if opts.resident:
            ds = row['ds']
            if ds not in resident:
                cmd[5] = '--resident'
                env['OMP_NUM_THREADS'] = '32'
                proc = subprocess.Popen(cmd, env=env, text=True, bufsize=1,
                                        stdin=subprocess.PIPE, stdout=subprocess.PIPE)
                assert proc.stdout.readline().strip() == 'LOADED'
                resident[ds] = proc
            proc = resident[ds]
            assert not any(ch.isspace() for ch in str(query))
            print(query, t, algorithm, file=proc.stdin, flush=True)
            lines = []
            for line in proc.stdout:
                if line.startswith('EXIT '):
                    _, code, wall_ms = line.split()
                    rc, wall, error = int(code), float(wall_ms)/1000, ''
                    break
                lines.append(line)
            else:
                raise RuntimeError('resident parent exited early')
            msg = ''.join(lines)
        else:
            p = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=opts.seconds + 120)
            msg, rc, error = p.stdout, p.returncode, p.stderr
            wall = time.monotonic() - begin
        if rc == 0 and 'DONE ' in msg:
            record['status'] = 'OK'
        elif rc == -14 and 'READY ' in msg:
            record['status'] = 'TIMEOUT'
        else:
            record.update(status='WATCHDOG' if rc == -14 else 'CRASH', error=f'{rc} {error[-200:]}')
    except subprocess.TimeoutExpired as ex:
        msg = (ex.stdout or b'').decode(errors='replace')
        wall = time.monotonic() - begin
        record['status'] = 'WATCHDOG'
    record['wall'] = round(wall, 5)
    for line in msg.splitlines():
        if line.startswith(('PREP ', 'READY ', 'DONE ', 'Parallel ', 'Index ', 'Accounting ')):
            for k, v in re.findall(r'(\w+)=(\S+)', line):
                record['kernel' if k == 'algorithm' else k] = v
    output.with_suffix('.part').write_text(json.dumps(record))
    output.with_suffix('.part').rename(output)
    print(output.name, record['status'], record.get('prep'), record.get('ms'), record.get('pos'), flush=True)


def lane(i):
    resident = {}
    for j, row in enumerate(rows[i::len(nodes)]):
        for rep in range(opts.reps):
            tasks = list(itertools.product(opts.algos.split(','), [16, 32], versions))
            if (i+j+rep) % 2:
                tasks.reverse()
            for alg, t, version in tasks:
                run(nodes[i], row, alg, t, rep, resident, version)
    for proc in resident.values():
        proc.stdin.close()
        assert proc.wait(timeout=60) == 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('data', type=Path)
    parser.add_argument('exe', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--mode', default='safe_parallel')
    parser.add_argument('--algos', default='tf,sb')
    parser.add_argument('--reps', type=int, default=1)
    parser.add_argument('--per-cell', type=int, default=1)
    parser.add_argument('--seconds', type=int, default=6)
    parser.add_argument('--limit', type=int, default=0)
    parser.add_argument('--nodes', default='0,2,4,6')
    parser.add_argument('--resident', action='store_true')
    parser.add_argument('--full', action='store_true')
    parser.add_argument('--compare', nargs=2, type=Path, metavar=('BINARY', 'OUTPUT'))
    parser.add_argument('--layout-pair', action='store_true',
                        help='use the same executable twice, selecting byte then bits via PCSM_SAFE_DCS')
    opts = parser.parse_args()
    if opts.layout_pair and (not opts.compare or opts.exe != opts.compare[0]
                             or opts.output == opts.compare[1] or opts.mode != 'safe_parallel'):
        parser.error('--layout-pair requires --compare with the same executable and a separate output directory')
    folder = opts.output
    folder.mkdir(exist_ok=True)
    nodes = list(map(int, opts.nodes.split(',')))
    versions = [(folder, opts.exe, digest(opts.exe))]
    if opts.compare:
        if opts.resident:
            parser.error('paired comparison requires fresh processes')
        other, destination = opts.compare
        destination.mkdir(exist_ok=True)
        versions.append((destination, other, digest(other)))
    with (opts.data / 'eligibility.csv').open() as f:
        active = {(r['ds'], r['size'], r['rank']) for r in csv.DictReader(f)
                  if r['valid'] == 'ok' and int(r['expected_applied'])}
    with (opts.data / 'catalog.csv').open() as f:
        catalog = list(csv.DictReader(f))
    groups = {}
    for row in catalog:
        key = (row['ds'], row['size'])
        if (opts.full and row['valid'] in ('ok', 'non_simple')) or (
                not opts.full and key + (row['rank'],) in active):
            groups.setdefault(key, []).append(row)
    assert len(groups) == 20
    rows = [group[k] for k in range(opts.per_cell) for group in groups.values() if k < len(group)]
    if opts.full:
        rows = sorted((r for g in groups.values() for r in g),
                      key=lambda r: (int(r['rank']), digest_sort(r['path'])))
    with concurrent.futures.ThreadPoolExecutor(len(nodes)) as pool:
        list(pool.map(lane, range(len(nodes))))
