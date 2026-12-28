"""Secondary sweeps. No code here is used to choose an engine for a test case."""
import csv
from collections import defaultdict
import sys
from pathlib import Path
from summarize import read, key, result, save

def summary(paths,ds="LS",n=45):
    by_name=defaultdict(dict)
    previous={}
    for f in paths:
        for r in read(f):
            k=key(r)
            assert k[2]<10 and r['ds']==ds and int(r['t'])==16 and r['status'] in ('timeout','ok')
            b=r['binary']
            assert k not in by_name[b]
            by_name[b][k]=r
            if r['status']=='ok':
                v=tuple(int(r[c]) for c in result)
                assert previous.setdefault(k,v)==v,(b,k,previous[k],v)
    first=next(iter(by_name))
    ref=by_name[first]
    assert len(ref)==n
    for b,rows in by_name.items():
        assert rows.keys()==ref.keys()
        good=[k for k in ref if ref[k]['status']==rows[k]['status']=='ok']
        one=[k for k in ref if ref[k]['status']=='ok' and rows[k]['status']=='timeout']
        two=[k for k in ref if rows[k]['status']=='ok' and ref[k]['status']=='timeout']
        active=[k for k in good if int(ref[k]['applied'])]
        def cost(group,data,field='ms'):
            return sum(float(data[k][field]) for k in group)
        yield dict(reference=first,variant=b,files=len(rows),completed=len(good)+len(two),both=len(good),
                   lost=len(one),gained=len(two),common_active=len(active),active_wins=sum(float(ref[k]['ms'])>float(rows[k]['ms']) for k in active),
                   base_ms=cost(active,ref),variant_ms=cost(active,rows),base_search=cost(active,ref,'search'),variant_search=cost(active,rows,'search'),
                   base_visited=cost(active,ref,'visited') if 'visited' in ref[good[0]] else '',
                   variant_visited=cost(active,rows,'visited') if 'visited' in ref[good[0]] else '')

if __name__=='__main__':
    variants=sys.argv[1:]
    rows=list(summary(['sampled.csv']+['s'+x+'.csv' for x in variants])) + list(summary(['checkord.csv']+['p'+x+'.csv' for x in variants]))
    save('az_pilot_summary.csv',summary(['aznew.csv'],'AZ',50))
    save('ls_pilot_summary.csv',rows)
    print(Path('ls_pilot_summary.csv').read_text())
