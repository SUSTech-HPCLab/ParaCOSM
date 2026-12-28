"""Separate outstanding writes from the residual after both recorded intervals."""
from collections import defaultdict
from statistics import median

from summarize import read, write, total, focus

fields = ['advances', 'head_loads', 'remote_loads', 'span_ms', 'write', 'pending', 'drain', 'outside']
groups = {}
for name, source in [('old', 'baseline_trials'), ('new', 'trials')]:
    by_path = defaultdict(list)
    for r in read(source):
        search, end, pipeline = (float(r[k]) for k in ['search', 'end_ms', 'pipeline'])
        r['outside'] = float(r['ms']) - float(r['init']) - pipeline - float(r['tail'])
        assert r['outside'] >= -0.02
        r['pending'] = max(0.0, end - search)
        r['drain'] = pipeline - max(search, end)
        assert r['drain'] >= -0.0001
        assert abs(float(r['write']) - r['pending'] - r['drain']) < 0.0001
        by_path[r['path'], r['threads']].append(r)
    groups[name] = by_path

runs = []
for r in read('distinct100'):
    for t in ['16', '32']:
        key = (r['path'], t)
        item = dict(path=key[0], threads=t, short=r['short28'])
        for name, by_path in groups.items():
            assert len(by_path[key]) == 3
            for k in fields:
                item[name + '_' + k] = median(float(s[k]) for s in by_path[key])
        runs.append(item)
write('retirement', runs)
totals = []
for t in ['16', '32']:
    group = [r for r in runs if r['threads'] == t]
    for name, subset in [('fixed100', group), ('short28', [r for r in group if int(r['short'])]),
                         ('focus', [r for r in group if r['path'][3:] in focus])]:
        for field in fields:
            x, y = ('old_' + field, 'new_' + field)
            a, b = total(subset, x), total(subset, y)
            totals.append(dict(group=name, n=len(subset), threads=t, metric=field,
                               baseline=a, new=b, pct=100*(b/a-1) if a else '',
                               fewer=sum(r[y] < r[x] for r in subset)))
write('replay_summary', totals)
