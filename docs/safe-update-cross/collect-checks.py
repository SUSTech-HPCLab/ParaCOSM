"""Collect validation outcomes without embedding large per-update traces."""
from pathlib import Path
import csv, hashlib, re
from collections import Counter

folder=Path('exp')
with open('trace_checks.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('ds size rank q prefix baseline new outcome old_status old_count old_pos old_sha256 new_status new_count new_pos new_sha256'.split())
    for p in sorted((folder/'traces-candidatef').glob('*.csv')):
        row=next(csv.reader(p.open()))
        assert row[7]!='mismatch' and row[8] in ('ok','timeout') and row[12] in ('ok','timeout'), row
        w.writerow(row)
with open('graph_checks.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('kind ds size rank prefix applied sha256 graph_edges'.split())
    for p in sorted(folder.glob('cli-base-*.cli.trace')):
        a=Path(str(p).replace('.cli.trace','.cache.trace'))
        assert a.read_bytes()==p.read_bytes()
        d,n,k=p.name.split('.')[0].split('-')[2:]
        w.writerow(['CLI_cache',d,n,k,0,p.read_bytes().count(b'\n'),hashlib.sha256(p.read_bytes()).hexdigest(),''])
    for p in sorted(folder.glob('v-candidatef-*.ref.trace')):
        a=Path(str(p).replace('.ref.trace','.candidatef.trace'))
        assert a.read_bytes()==p.read_bytes()
        d,n,k,l=p.name.split('.')[0].split('-')[2:]
        counts=[re.search('Verified graph edges=(\\d+)',q.with_suffix('').read_text()).group(1) for q in (p,a)]
        assert counts[0]==counts[1]
        w.writerow(['graph_and_trace',d,n,k,l,p.read_bytes().count(b'\n'),hashlib.sha256(p.read_bytes()).hexdigest(),counts[0]])
print(Counter((r['prefix'],r['outcome']) for r in csv.DictReader(open('trace_checks.csv'))))
