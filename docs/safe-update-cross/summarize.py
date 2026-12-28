"""Paired, censored and shape-stratified summaries. The only input is the CSV bundle."""
import csv, statistics as stats, math, sys
from collections import defaultdict, Counter
from pathlib import Path

def read(name):
    with open(name) as f:
        yield from csv.DictReader(f)

def rounded(x):
    return round(x,6) if isinstance(x,float) else x

def save(name, rows):
    rows=list(rows)
    with open(name,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:rounded(v) for k,v in r.items()})

def key(r):
    return (r['ds'],int(r['size']),int(r['rank']))

def label(r):
    return ('old' if r['binary']=='reff' else 'new') + r['t']

cat={key(r):r for r in read('catalog.csv')}
shape={key(r):r for r in read('classes.csv')}
expected={key(r):int(r['expected_applied']) for r in read('eligibility.csv')}
times=['ms','init','search','write','span_ms','tail','pipeline','head_loads','advances']
result=['input','applied','pos','neg','changed','edges','final']
columns=['old16','old32','new16','new32']

def collapse(rows, reps, cap):
    group=defaultdict(dict)
    for r in rows:
        if int(r['rep']) not in reps:
            continue
        assert r['status'] in ('ok','timeout'),r
        assert r['binary'] in ('reff','candidatef') and r['mode']=='safe_parallel' and r['t'] in ('16','32')
        assert int(r['cap'])==cap and not int(r['limit'])
        g=group[key(r)]
        k=label(r),int(r['rep'])
        assert k not in g
        g[k]=r
    for ident,g in sorted(group.items()):
        d,n,i=ident
        q=cat[ident]
        s=shape[ident]
        x=dict(ds=d,size=n,rank=i,q=q['q'],valid=q['valid'],split=q['split'],class_rank=int(s['class_rank']),
               edges_q=int(s['simple_edges']),leaves=int(s['leaves']),kind=q['kind'],reps=len(reps),cap=cap)
        assert len(g)==4*len(reps),ident
        answers={tuple(int(r[f]) for f in result) for r in g.values() if r['status']=='ok'}
        assert len(answers)<=1,(ident,answers)
        x['input']=int(next(iter(g.values()))['input'])
        x['expected_applied']=expected[ident]
        if answers:
            x.update(zip(result,answers.pop()))
            assert x['applied']==x['expected_applied'],ident
            x['all_changes_at_cap']=int(x['changed']>0 and x['pos']==x['changed']*4294967295)
        for col in columns:
            members=[g[col,r] for r in reps]
            done=[r for r in members if r['status']=='ok']
            x[col+'_done']=len(done)
            x[col+'_restricted']=stats.mean(min(cap*1000,float(r.get('ms') or cap*1000)) for r in members)
            if len(done)==len(reps):
                for field in times:
                    x[col+'_'+field]=stats.mean(float(r[field]) for r in done)
        for a,b,name in [('old16','new16','speed16'),('old32','new32','speed32'),('old16','old32','scale_old'),('new16','new32','scale_new')]:
            if a+'_ms' in x and b+'_ms' in x:
                x[name]=x[a+'_ms']/x[b+'_ms']
        yield x

def ratio(a,b):
    return a/b if b else None

def paired(data,a,b,name):
    group=[r for r in data if a+'_ms' in r and b+'_ms' in r]
    first=sum(a+'_ms' in r for r in data)-len(group)
    second=sum(b+'_ms' in r for r in data)-len(group)
    result={name+'_pairs':len(group),name+'_a_only':first,name+'_b_only':second,
            name+'_neither':len(data)-len(group)-first-second}
    if not group:
        return result
    def total(col,metric):
        return math.fsum(r[col+'_'+metric] for r in group)
    speeds=[r[a+'_ms']/r[b+'_ms'] for r in group]
    result.update({name+'_wins':sum(s>1 for s in speeds),name+'_median':stats.median(speeds),
                   name+'_geomean':stats.geometric_mean(speeds),name+'_ratio':sum(r[a+'_ms'] for r in group)/total(b,'ms')})
    for col in (a,b):
        result[name+'_'+col+'_mean']=total(col,'ms')/len(group)
        result[name+'_'+col+'_Mupdates_s']=sum(r['input'] for r in group)/(total(col,'ms')*1000)
    return result

def summarize(rows):
    x={'n':len(rows),'zero_applied':sum(r.get('applied')==0 for r in rows),
       'unknown_applied':sum('applied' not in r for r in rows)}
    for c in columns:
        x[c+'_complete']=sum(c+'_ms' in r for r in rows)
        x[c+'_restricted_mean']=stats.mean(r[c+'_restricted'] for r in rows)
    for a,b,tag in [('old16','new16','speed16'),('old32','new32','speed32'),('old16','old32','scale_old'),('new16','new32','scale_new')]:
        x.update(paired(rows,a,b,tag))
    common=[r for r in rows if all(c+'_ms' in r for c in columns)]
    x['common']=len(common)
    if common:
        for c in columns:
            for metric in times:
                x['common_'+c+'_'+metric]=stats.mean(r[c+'_'+metric] for r in common)
    return x

def subsets(rows):
    for d in ('AZ','LJ','LS','OK'):
        main=[x for x in rows if x['ds']==d and x['valid']=='ok']
        test=[x for x in main if x['rank']>=10]
        groups={'simple':main,'test':test,'novel':[x for x in test if x['rank']==x['class_rank']],
                'pilot':[x for x in main if x['rank']<10],
                'test_active':[x for x in test if x['expected_applied']>0],
                'test_empty':[x for x in test if x['expected_applied']==0],
                'normalized':[x for x in rows if x['ds']==d and x['valid']=='non_simple'],
                'normalized_test':[x for x in rows if x['ds']==d and x['valid']=='non_simple' and x['rank']>=10]}
        for group,subset in groups.items():
            for n in [0,6,7,8,9,10]:
                data=[r for r in subset if not n or r['size']==n]
                if data:
                    yield dict(ds=d,group=group,size=n or 'all',**summarize(data))

def process(infile, out, reps, cap, expected=None):
    data=list(collapse(read(infile),reps,cap))
    if expected is not None:
        assert len(data)==expected,(infile,len(data),expected)
    save(out+'pairs.csv',data)
    save(out+'summary.csv',subsets(data))
    return data

if __name__=='__main__':
    if len(sys.argv)>1:
        process(sys.argv[1],'pilot_',range(1),6)
        sys.exit()
    process('trials.csv','',range(1),6,1951)
    if Path('repeats.csv').exists():
        process('repeats.csv','repeat_',range(3),6,389)
    if Path('long.csv').exists():
        process('long.csv','long_',range(1),60)
