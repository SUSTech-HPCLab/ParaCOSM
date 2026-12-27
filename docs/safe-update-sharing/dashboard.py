"""Render an offline comparison from the three-run medians."""
import json
from pathlib import Path
from summarize import read

rows = read('matched100')
shapes = json.loads(Path('topology.json').read_text())
assert len(rows) == 100
metrics = ['search', 'ms', 'init', 'span_ms', 'write', 'advances', 'head_loads', 'wall_s']
records = []
for r in rows:
    g = shapes[r['id']]
    assert len(g['pos']) == int(r['vertices']) and len(g['edges']) == int(r['edges'])
    data = {k: [float(r[prefix + k + t]) for prefix in ('repeat_', '') for t in ('16', '32')]
            for k in metrics}
    records.append(dict(name=r['path'][3:], graph=g, stats=data, short=int(r['short28'])))
page = Path('template.html').read_text()
Path('Amazon.html').write_text(page.replace('/*RECORDS*/', json.dumps(records, separators=(',', ':'))))
