"""Summarize experiments on reuse of the prefix order decision."""
from collections import defaultdict
from summarize import read,stats,save,key,result,expected
from pathlib import Path

def compare(file):
    g=defaultdict(lambda:defaultdict(list))
    answers={}
    for r in read(file):
        k=key(r)
        assert r['status'] in ('ok','timeout') and r['ds']=='AZ'
        if r['status']=='ok':
            z=tuple(int(r[f]) for f in result)
            assert z==answers.setdefault(k,z) and z[1]==expected[k]
        g[r['binary'],r['t']][k].append(r)
    for (b,t),by in sorted(g.items()):
        base=g['candidatef',t]
        assert base.keys()==by.keys()
        def done(rows):
            assert len(rows)==3
            return all(x['status']=='ok' for x in rows)
        def ms(group,k,f='ms'):
            return stats.mean(float(r[f]) for r in group[k])
        for n in (0,6,7,8,9,10):
            keys=[k for k in by if not n or k[1]==n]
            common=[k for k in keys if done(base[k]) and done(by[k])]
            if not common:continue
            before=[ms(base,k) for k in common]
            after=[ms(by,k) for k in common]
            yield dict(binary=b,t=t,size=n or 'all',n=len(keys),both=len(common),base_ms=sum(before),ms=sum(after),
                       search_ms=sum(ms(by,k,'search') for k in common),
                       ratio=sum(before)/sum(after),median=stats.median(x/y for x,y in zip(before,after)),
                       wins=sum(y<x for x,y in zip(before,after)),regress=sum(y>1.2*x and y>x+10 for x,y in zip(before,after)))

if __name__=='__main__':
    save('tune_summary.csv',compare('tune.csv'))
    if Path('tune_extra.csv').exists():
        save('tune_extra_summary.csv',compare('tune_extra.csv'))
    if Path('azflags.csv').exists():
        save('azflags_summary.csv',compare('azflags.csv'))
