"""Group connected simple queries by labelled graph isomorphism, ignoring vertex IDs."""
from collections import defaultdict
import csv
from pathlib import Path
import sys


def load(r):
    n = int(r['size'])
    labels = [None] * n
    adj = [dict() for _ in labels]
    for raw in Path(r['path']).read_text().splitlines():
        f = raw.split()
        if not f:
            continue
        i, j = int(f[1]), int(f[2])
        if f[0] == 'v':
            labels[i] = j
        elif f[0] == 'e' and j not in adj[i]:
            adj[i][j] = adj[j][i] = int(f[3])
    sig = [(labels[i], tuple(sorted((edge, labels[j]) for j, edge in row.items()))) for i, row in enumerate(adj)]
    return sig, adj


def isomorphic(a, b):
    sa, aa = a
    sb, ab = b
    cand = [[j for j, sj in enumerate(sb) if sj == s] for s in sa]
    assigned = {}
    order = sorted(range(len(sa)), key=lambda i: (len(cand[i]), -len(aa[i])))

    def match(d):
        if d == len(order):
            return True
        i = order[d]
        for j in cand[i]:
            if j in assigned.values():
                continue
            if all(aa[i].get(u) == ab[j].get(v) for u, v in assigned.items()):
                assigned[i] = j
                if match(d + 1):
                    return True
                del assigned[i]
        return False

    return match(0)


out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['ds','size','rank','class_rank','simple_edges','max_degree','leaves','label_count'])
groups = defaultdict(list)
for r in csv.DictReader(open('catalog.csv')):
    if r['valid'] == 'disconnected':
        continue
    g = load(r)
    key = (r['ds'],r['size'],r['valid'],tuple(sorted(g[0])))
    for index, h in groups[key]:
        if isomorphic(g,h):
            break
    else:
        index = r['rank']
        groups[key].append((index,g))
    deg = list(map(len,g[1]))
    out.writerow([r['ds'],r['size'],r['rank'],index,sum(deg)//2,max(deg),deg.count(1),len({v[0] for v in g[0]})])
