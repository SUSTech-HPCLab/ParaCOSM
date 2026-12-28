"""Check results across deadlines and thread counts, including asymmetric timeouts."""
from pathlib import Path
from collections import defaultdict, Counter
from summarize import cat, expected, key, read, result, save, stats, paired

audit={r['ds']:r for r in read('audit.csv')}
seen={}
digests={}
first={}
base=('reff','candidatef')
typical=(16,32)
sweep=(1,8,16,32,64,128)

def verify(name,targets,cap=6,reps=1,threads=typical,binaries=base):
    rows=list(read(name+'.csv'))
    ids={(k,b,t,rep) for k in targets for b in binaries for t in threads for rep in range(reps)}
    counts=Counter()
    for r in rows:
        k=key(r)
        ident=k,r['binary'],int(r['t']),int(r['rep'])
        ids.remove(ident)
        assert r['mode']=='safe_parallel' and int(r['limit'])==0 and int(r['cap'])==cap,ident
        assert r['q']==cat[k]['q'] and r['valid']==cat[k]['valid'] and r['split']==cat[k]['split'],ident
        assert r['exe'] and digests.setdefault(r['binary'],r['exe'])==r['exe'],ident
        assert r['status'] in ('ok','timeout') and r['input']==audit[r['ds']]['updates'],ident
        if name=='trials':
            first[ident]=r
        if name=='repeats' and int(r['rep'])==0:
            assert first[ident]==r,ident
        counts[r['status']]+=1
        if r['status']=='timeout':
            continue
        values=tuple(int(r[f]) for f in result)
        n,a,pos,neg,changed,edges,final=values
        assert 0<=changed<=a==expected[k]<=n==edges and a==int(r['jobs']),ident
        assert changed<=pos<=changed*4294967295 and neg==0 and int(audit[k[0]]['base'])+a==final,ident
        assert float(r['ms'])>0 and all(float(r[x])>=0 for x in ('init','search','write','span_ms','tail')),ident
        assert seen.setdefault(k,values)==values,(ident,seen[k],values)
    assert not ids,(name,len(ids))
    print(name,len(rows),'ok',counts['ok'],'timeout',counts['timeout'],'equal where available')
    return rows

def scaling(rows):
    by_file=defaultdict(dict)
    for r in rows:
        x=by_file[key(r)]
        if r['status']=='ok':
            x[r['t']+'_ms']=float(r['ms'])
        x['input']=int(r['input'])
    common=[x for x in by_file.values() if all(str(t)+'_ms' in x for t in sweep)]
    for t in sweep:
        f=str(t)+'_ms'
        finished=[x[f] for x in by_file.values() if f in x]
        x=dict(t=t,files=len(by_file),finished=len(finished),mean_ms=stats.mean(finished) if finished else None,common=len(common))
        if common:
            a=[r[f] for r in common]
            b=[r['1_ms'] for r in common]
            x.update(common_mean=stats.mean(a),common_speed=sum(b)/sum(a),
                     common_geomean=stats.geometric_mean(i/j for i,j in zip(b,a)))
        for first in (1,16):
            x.update(paired(list(by_file.values()),str(first),str(t),'vs'+str(first)))
        yield x

def run():
    eligible=set(expected)
    assert len(eligible)==1951 and eligible=={k for k,r in cat.items() if r['valid']!='disconnected'}
    verify('trials',eligible)
    if Path('repeats.csv').exists():
        verify('repeats',[k for k in eligible if 10<=k[2]<30],reps=3)
    if Path('long.csv').exists():
        verify('long',[k for k in eligible if 10<=k[2]<12],cap=60)
    if Path('scale.csv').exists():
        raw=verify('scale',[k for k in eligible if 10<=k[2]<12 and k[0]=='LJ'],cap=60,threads=sweep,binaries=('candidatef',))
        save('scale_summary.csv',scaling(raw))
    if Path('confirm.csv').exists():
        verify('confirm',[k for k in eligible if k[0] in ('LJ','OK') and 10<=k[2]<14],binaries=('candidatef','bufferf'))
    if Path('later.csv').exists():
        verify('later',[k for k in eligible if k[0]=='LS'],binaries=('deferf',))
    if Path('tune_extra.csv').exists():
        verify('tune_extra',[k for k in eligible if k[0]=='AZ' and 10<=k[2]<30],reps=3,binaries=('candidatef','cautiousf'))
    if Path('adverse.csv').exists():
        verify('adverse',{key(r) for r in read('regressions.csv')},reps=3)
    if Path('lssteps.csv').exists():
        verify('lssteps',{key(r) for r in read('regressions.csv') if r['ds']=='LS'},
               binaries=('typedf','sparsef','skewf','mixf','candidatef'))
    if Path('lslong.csv').exists():
        verify('lslong',{key(r) for r in read('regressions.csv') if r['ds']=='LS'},cap=60)
    for d,name,bins in [('LS','lsflags',('candidatef','residualf','symmf')),('AZ','azflags',('candidatef','cautiousf','fixedf'))]:
        if Path(name+'.csv').exists():
            verify(name,{key(r) for r in read('regressions.csv') if r['ds']==d},binaries=bins,reps=3 if d=='AZ' else 1)
    print('unique answers checked',len(seen),'of',len(eligible))
    print('binary hashes',digests)

if __name__=='__main__':
    run()
