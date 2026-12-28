"""Convert gated perf stat CSV files from measure-pmu. Keep the two runs separate."""
import csv
import math
from pathlib import Path
import re
import sys

CORE = {
    'mem_load_retired.l3_miss': 'l3_miss',
    'mem_load_l3_miss_retired.local_dram': 'local_dram',
    'mem_load_l3_miss_retired.remote_dram': 'remote_dram',
}


def parse(path):
    mode, query, threads, trial, version = path.stem.split('-')
    log = path.with_suffix('.log').read_text()
    ms = float(re.search(r'team_ms=([\d.]+)', log)[1])
    if not ms > 0 or 'positive matches.' not in log:
        raise ValueError(f'incomplete search in {path}')
    record = dict(query='8v/Q_'+query, threads=threads, trial=trial,
                  version=version, team_ms=ms)
    counts = {}
    running = []
    for row in csv.reader(path.read_text().splitlines(), delimiter=';'):
        if not row or row[0].startswith('#'):
            continue
        if len(row) < 5:
            raise ValueError(f'unexpected perf output in {path}: {row}')
        value, unit, event, time_ns, pct = (x.strip() for x in row[:5])
        event = event.removesuffix(':u')
        if event in counts or float(time_ns) <= 0:
            raise ValueError(f'duplicate or inactive event in {path}: {row}')
        count = float(value)
        running.append(float(pct.rstrip('%')))
        if not math.isfinite(count) or count < 0 or not 0 < running[-1] <= 100:
            raise ValueError(f'invalid counter in {path}: {row}')
        if mode == 'imc':
            # perf reports the scale from sysfs for named events on this host.
            if unit == 'MiB':
                count *= 2**20
            elif unit == '':
                count *= 64
            else:
                raise ValueError(f'unknown IMC unit {unit!r}')
        elif unit:
            raise ValueError(f'unknown core unit {unit!r}')
        counts[event] = count
    if mode == 'core':
        if counts.keys() != CORE.keys():
            raise ValueError(f'expected three retired load events in {path}')
        record.update({CORE[k]: counts[k] for k in CORE})
        dram = record['remote_dram'] + record['local_dram']
        record['remote_fraction'] = record['remote_dram']/dram if dram else ''
    else:
        for op in ('read', 'write'):
            keys = [f'uncore_imc_{i}/cas_count_{op}/' for i in range(6)]
            nbytes = sum(counts.pop(k) for k in keys)
            record[op+'_GiB_s'] = nbytes * 1000 / (2**30 * ms)
        if counts:
            raise ValueError(f'extra IMC events in {path}')
    record['min_running_pct'] = min(running)
    return record


if __name__ == '__main__':
    root = Path(sys.argv[1] if len(sys.argv) > 1 else 'pmu')
    for mode in ('core', 'imc'):
        files = sorted(root.glob(mode+'-*.csv'))
        if not files:
            print(f'No {mode} files in {root}', file=sys.stderr)
            continue
        rows = [parse(path) for path in files]
        with (root/(mode+'_summary.csv')).open('w', newline='') as output:
            writer = csv.DictWriter(output, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        print(mode, len(rows), 'of 36 windows, minimum running %:',
              min(row['min_running_pct'] for row in rows))
