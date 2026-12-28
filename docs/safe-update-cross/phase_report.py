"""Mean phase times on the same completed nonempty files within a diagnostic group."""
from summarize import key,read,result,save,stats,expected
from collections import defaultdict
from pathlib import Path
metrics='layout plan filter pack alloc reserve refine_ms init search write span_ms ms'.split()
derived={}

def collect(group):
    rows=list(read(group+'.csv'))
    for d in sorted({r['ds'] for r in rows}):
        by=defaultdict(dict)
        for r in rows:
            if r['ds']!=d:continue
            k=key(r)
            assert r['status'] in ('ok','timeout') and r['t']=='16' and int(r['rank'])<5
            if r['status']=='ok':
                values=tuple(int(r[x]) for x in result)
                assert derived.setdefault(k,values)==values and int(r['applied'])==expected[k]
            assert k not in by[r['binary']]
            by[r['binary']][k]=r
        first=by['phase_candidatef']
        assert first and all(x.keys()==first.keys() for x in by.values())
        common=[k for k in first if all(x[k]['status']=='ok' and x[k]['layout'] for x in by.values())]
        for b,g in sorted(by.items()):
            summary=dict(run=group,ds=d,binary=b,all_files=len(first),complete=sum(r['status']=='ok' for r in g.values()),
                         common_nonempty=len(common),wins=sum(float(g[k]['ms'])<float(first[k]['ms']) for k in common))
            for m in metrics:
                summary[m+'_mean']=stats.mean(float(g[k][m]) for k in common)
                summary[m+'_median']=stats.median(float(g[k][m]) for k in common)
            yield summary

if __name__=='__main__':
    save('phase_summary.csv',(r for group in ('clocks','filter','firsttouch','compact') for r in collect(group)))
