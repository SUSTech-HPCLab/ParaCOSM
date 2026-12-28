"""An independent expected applied count for these unique, absent insertion edges."""
import csv
import hashlib
import mmap
import struct
import sys
from collections import Counter
from pathlib import Path

def triple(a,b,c):
    return (a,b,c) if a<b else (b,a,c)

def histogram(d,audit):
    assert audit['existing']=='0' and audit['distinct_updates']==audit['updates']
    with open('exp/'+d+'.bin','rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as data:
        magic,n,base,vl,el,m=struct.unpack_from('=6I',data)
        assert magic==0x53414645 and n==int(audit['slots']) and base==int(audit['base']) and m==int(audit['updates'])
        with memoryview(data)[24:24+4*n].cast('I') as labels:
            with memoryview(data)[-12*m:] as stream:
                counts=Counter(triple(labels[a],labels[b],c) for a,b,c in struct.iter_unpack('=3I',stream))
    assert sum(counts.values())==m
    return counts

def query(r):
    raw=Path(r['path']).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==r['sha256']
    labels={}
    edges={}
    for s in raw.decode().splitlines():
        f=s.split()
        if not f: continue
        if f[0]=='v':
            labels[int(f[1])]=int(f[2])
        elif f[0]=='e':
            a,b,c=map(int,f[1:4])
            edges.setdefault((min(a,b),max(a,b)),c)
    return {triple(labels[a],labels[b],c) for (a,b),c in edges.items()}

counts={a['ds']:histogram(a['ds'],a) for a in csv.DictReader(open('audit.csv'))}
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow('ds size rank q valid triples expected_applied'.split())
for r in csv.DictReader(open('catalog.csv')):
    if r['valid']=='disconnected': continue
    keys=query(r)
    out.writerow([r[k] for k in ('ds','size','rank','q','valid')]+[len(keys),sum(counts[r['ds']][k] for k in keys)])
