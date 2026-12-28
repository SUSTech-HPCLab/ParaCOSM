"""Re-run every simple test file that crossed the exploratory regression thresholds."""
import csv
import sys
from pathlib import Path

def ident(r):
    return r['ds'],r['size'],r['rank']

def select(rows):
    flags={ident(r) for r in csv.DictReader(open('regressions.csv')) if r['ds'] in datasets.split(',')}
    # Spread each dataset across lanes. Keep all adverse files, including
    # different IDs that have the same labelled graph.
    keep=[r for r in rows if ident(r) in flags]
    assert len(keep)==len(flags)
    return sorted(keep,key=lambda r:r['ds'])

if __name__=='__main__':
    s=Path('screen.py').read_text()
    assert s.count('cpusets=list(')==1
    s=s.replace('cpusets=list(', 'rows=select(rows)\ncpusets=list(')
    name=sys.argv[1] if len(sys.argv)>1 else 'adverse'
    datasets,binaries,reps={
        'adverse':('AZ,LJ,LS,OK','reff,candidatef','3'),
        'lssteps':('LS','typedf,sparsef,skewf,mixf,candidatef','1'),
        'lslong':('LS','reff,candidatef','1'),
        'lsflags':('LS','candidatef,residualf,symmf','1'),
        'azflags':('AZ','candidatef,cautiousf,fixedf','3')
    }[name]
    sys.argv=['screen.py',name,binaries,datasets,'10:100','16,32','60' if name=='lslong' else '6','0',reps]
    exec(compile(s,'screen.py','exec'))
