"""Supplementary mode comparison. Keep fixed prefixes and complete streams separate."""
from collections import defaultdict
from summarize import read,save,key
import statistics as st

records=list(read('modes.csv'))
assert len(records)==320
modes=['batch3','safe_omp','safe_tf','safe_parallel']
groups=defaultdict(list)
for r in records:
    groups[r['limit'],key(r)].append(r)
assert len(groups)==40
for (lim,k),runs in groups.items():
    complete=[r for r in runs if r['status']=='ok']
    values={tuple(r[f] for f in ['input','changed','pos','neg','final']) for r in complete}
    if len(values)>1:
        print('mismatch',lim,k,values)
    for r in runs:
        r['comparable']=len(values)<=1
        assert r['status'] in ('ok','timeout'),r

def summarize():
    for lim in ['4096','0']:
        for t in ['16','32']:
            for d in ['AZ','LJ','LS','OK','all']:
                selected=[r for r in records if r['limit']==lim and r['t']==t and (d=='all' or r['ds']==d)]
                c={key(r):r for r in selected if r['mode']=='safe_parallel' and r['status']=='ok' and r['comparable']}
                for mode in modes:
                    trials=[r for r in selected if r['mode']==mode]
                    done=[r for r in trials if r['status']=='ok']
                    pairs=[r for r in done if key(r) in c]
                    ratio=[float(r['ms'])/float(c[key(r)]['ms']) for r in pairs]
                    yield dict(prefix=lim,t=t,ds=d,mode=mode,n=len(trials),complete=len(done),
                               mean_ms=st.mean(float(r['ms']) for r in done) if done else None,
                               restricted_mean=st.mean(min(float(r['ms'] or 6000),6000) for r in trials),
                               mismatched=sum(not r['comparable'] for r in done),
                               pairs=len(pairs),candidate_wins=sum(x>1 for x in ratio),
                               median_speed=st.median(ratio) if ratio else None,
                               total_speed=sum(float(r['ms']) for r in pairs)/sum(float(c[key(r)]['ms']) for r in pairs) if pairs else None)
save('mode_summary.csv',summarize())
