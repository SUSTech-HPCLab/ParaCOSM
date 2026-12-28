"""Finish-time proxy per worker before joining the helper pool. Not CPU utilization."""
from summarize import read,save,result,key,stats,expected
from collections import defaultdict

def report(name):
    groups=defaultdict(list)
    seen={}
    ref={key(r):tuple(int(r[x]) for x in result) for r in read('trials.csv') if r['status']=='ok' and r['ds']=='LJ'}
    for r in read(name+'.csv'):
        k=key(r)
        assert r['t']=='32' and r['ds']=='LJ' and k[2]<2 and r['status'] in ('ok','timeout')
        groups[k,r['binary']].append(r)
        if r['status']!='ok':continue
        out=tuple(int(r[f]) for f in result)
        assert ref.setdefault(k,out)==out and out==seen.setdefault(k,out) and int(r['applied'])==expected[k]
        finish=list(map(float,r['load_ms'].split(',')))
        work=list(map(int,r['chunk_jobs'].split(',')))
        assert len(finish)==len(work)==32 and sum(work)==expected[k]
        assert abs(max(finish)-float(r['search']))<0.1 and min(finish)>0
        if r['binary'] in ('equalf','equalsyncf'):assert max(work)-min(work)<=16
        r.update(finish_p50=stats.median(finish),frontier=max(finish)/stats.median(finish),
                 finish_mean=stats.mean(finish),early_gap=max(finish)-stats.median(finish))
    assert len(groups)==30
    for ((ds,n,i),b),rows in sorted(groups.items()):
        assert sorted(int(r['rep']) for r in rows)==[0,1,2]
        done=[r for r in rows if r['status']=='ok']
        x=dict(size=n,rank=i,q=rows[0]['q'],binary=b,finished=len(done))
        if len(done)==3:
            for f in ('ms','init','search','finish_p50','finish_mean','early_gap','frontier','write','span_ms','writers','min_jobs','max_jobs','splits','stolen'):
                x[f]=stats.mean(float(r[f]) for r in done)
        yield x

if __name__=='__main__':
    for name in ('balance','synced'):
        save(name+'_summary.csv',report(name))
