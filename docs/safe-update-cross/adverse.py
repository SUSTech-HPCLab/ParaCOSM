"""Re-run every simple test file that crossed the exploratory regression thresholds."""
import csv
import sys
from pathlib import Path

def ident(r):
    return r['ds'],r['size'],r['rank']

def select(rows):
    flags={ident(r) for r in csv.DictReader(open('regressions.csv'))}
    # Spread each dataset across lanes. Keep all adverse files, including
    # different IDs that have the same labelled graph.
    keep=[r for r in rows if ident(r) in flags]
    assert len(keep)==len(flags)
    return sorted(keep,key=lambda r:r['ds'])

if __name__=='__main__':
    s=Path('screen.py').read_text()
    assert s.count('cpusets=list(')==1
    s=s.replace('cpusets=list(', 'rows=select(rows)\ncpusets=list(')
    sys.argv=['screen.py','adverse','reff,candidatef','AZ,LJ,LS,OK','10:100','16,32','6','0','3']
    exec(compile(s,'screen.py','exec'))
