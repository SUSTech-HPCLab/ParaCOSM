"""A fresh adjacent old/new comparison, independent of the three main rounds."""
import concurrent.futures
import csv
import json
from pathlib import Path
import sys
import sweep

rows = list(csv.DictReader(open('previous/distinct100.csv')))
assert len(rows) == len({r['path'] for r in rows}) == 100
sweep.root = Path('paired')
sweep.root.mkdir(exist_ok=True)


def lane(node):
    items = [r for r in rows if int(r['node']) == node]
    observations = []
    for i, r in enumerate(items):
        for t in ((16, 32) if (i + node//2) % 2 else (32, 16)):
            order = ('old', 'new') if (i//2 + node//2 + t//16) % 2 else ('new', 'old')
            idx = int(r['id'])
            for pos, exe in enumerate(order):
                if '--verify' in sys.argv:
                    log = sweep.root / f'{exe}-{idx}-{t}-1.json'
                    data = json.loads(log.read_text())
                else:
                    data = sweep.run((idx, r['path'], node), exe, t, 1)
                assert data['ok'] and data['exe'] == exe and data['threads'] == t
                assert data['path'] == r['path'] and data['active'] == t and data['domains'] == t // 16
                for key in ('applied', 'positive', 'negative', 'unsafe'):
                    assert data[key] == int(r[key]), (idx, t, exe, key)
                observations.append(dict(position=pos + 1, **data))
    return observations


with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    observed = [d for batch in pool.map(lane, sweep.pool) for d in batch]
assert len(observed) == 400
with open('paired.csv', 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=observed[0].keys())
    writer.writeheader()
    writer.writerows(observed)
for k in ('init','search','span_ms','write','ms'):
    times = [sum(d[k] for d in observed if d['exe']==exe and d['threads']==t)
             for t in (16,32) for exe in ('old','new')]
    print(k, *[round(t,3) for t in times], 'new/old at 32', round(times[3]/times[2],4),
          'scaling', round(times[0]/times[2],4), round(times[1]/times[3],4))
