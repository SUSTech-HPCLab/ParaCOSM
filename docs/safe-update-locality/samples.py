from pathlib import Path
import csv,re,sys
ref={int(r['id']):r for r in csv.DictReader(open('previous/distinct100.csv'))}
out=[]
for file in sorted(Path('samples').glob('*.log')):
    q,t,exe=file.stem.split('-')
    q,t=int(q),int(t)
    raw=file.read_text()
    if 'positive matches.' not in raw: continue
    assert ref[q]['positive']==re.search(r'(\d+) positive matches',raw)[1]
    assert ref[q]['applied']==re.search(r'applied=(\d+)',raw)[1]
    lines=[list(map(int,line.split()[1:])) for line in raw.splitlines() if line.startswith('SAMPLE ')]
    assert len(lines)==t,(file,len(lines))
    pages=[line.split()[1:] for line in raw.splitlines() if line.startswith('PAGES ')]
    r=dict(query='8v/Q_'+str(q),threads=t,exe=exe)
    for i,k in enumerate(['offsets','targets','mask']):
        for j,name in enumerate(['total','remote','unknown']):
            r[k+'_'+name]=sum(line[1+i*3+j] for line in lines)
        for node in ('0','1'):
            r[k+'_node'+node]=sum(int(n) for typ,loc,n in pages if loc==node and typ==k)
    for i,k in enumerate(['entries','short','low','cross']):
        r[k]=sum(line[10+i] for line in lines)
    out.append(r)
    if t==32:
        def frac(a,b):return round(100*a/max(1,b),1)
        print(q,exe,r['offsets_total'],*[frac(r[k+'_node0'],r[k+'_node1']+r[k+'_node0']) for k in ['offsets','targets']],*[frac(r[k+'_remote'],r[k+'_total']) for k in ['offsets','targets','mask']],*[frac(r[k],r['offsets_total']) for k in ['short','low','cross']])
if '--final' in sys.argv:
    assert len(out)==24
    assert {r['exe'] for r in out}=={'base','view','round','safe_updates'}
with open('samples.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
