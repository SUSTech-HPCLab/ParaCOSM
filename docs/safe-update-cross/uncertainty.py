"""Stratified cluster resampling over query classes, not over threads or repetitions."""
from collections import defaultdict
from random import Random
from statistics import quantiles
from summarize import read, save
import sys

draws=2000
seed=258741
configs=[('old16','new16','speed16'),('old32','new32','speed32'),
         ('old16','old32','scale_old'),('new16','new32','scale_new')]
names=('old16','old32','new16','new32')

def sample_group(rows):
    # Reduce a cluster once. Resample whole clusters within each size stratum.
    by=defaultdict(lambda:defaultdict(lambda:[0.]*17))
    for r in rows:
        dst=by[r['size']][r['class_rank']]
        dst[16]+=1
        for j,(a,b,_) in enumerate(configs):
            if r[a+'_ms'] and r[b+'_ms']:
                dst[2*j]+=float(r[a+'_ms'])
                dst[2*j+1]+=float(r[b+'_ms'])
        for j,c in enumerate(names):
            dst[8+j]+=float(r[c+'_restricted'])
            dst[12+j]+=int(bool(r[c+'_ms']))
    strata=[list(v.values()) for v in by.values()]
    classes=sum(map(len,strata))
    def metrics(data):
        sums=list(map(sum,zip(*data)))
        for j,(a,b,_) in enumerate(configs):
            x,y=names.index(a),names.index(b)
            yield sums[2*j]/sums[2*j+1] if sums[2*j+1] else None
            yield sums[8+x]/sums[8+y]
            yield 100*(sums[12+y]-sums[12+x])/sums[16]
    rng=Random(seed)
    point=list(metrics([x for group in strata for x in group]))
    values=[[] for _ in point]
    for _ in range(draws):
        draw=[x for group in strata for x in rng.choices(group,k=len(group))]
        for sample,v in zip(values,metrics(draw)):
            if v is not None: sample.append(v)
    for j,(estimate,dist) in enumerate(zip(point,values)):
        if len(dist)<2:continue
        cuts=quantiles(dist,n=40,method='inclusive')
        yield dict(contrast=configs[j//3][2],metric=('paired_ratio','restricted_ratio','completion_difference_pp')[j%3],
                   files=len(rows),classes=classes,point=estimate,p025=cuts[0],p975=cuts[-1],
                   valid_draws=len(dist),draws=draws,seed=seed)

def intervals(rows):
    for d in ('AZ','LJ','LS','OK'):
        test=[r for r in rows if r['ds']==d and r['valid']=='ok' and int(r['rank'])>=10]
        groups={'test':test}
        if d=='LS':
            groups.update(test_active=[r for r in test if int(r['expected_applied'])>0],
                          test_empty=[r for r in test if int(r['expected_applied'])==0])
        for label,g in groups.items():
            if g:
                for fields in sample_group(g):
                    yield dict(ds=d,group=label,**fields)

if __name__=='__main__':
    prefix=sys.argv[1] if len(sys.argv)>1 else ''
    save(prefix+'intervals.csv',intervals(list(read(prefix+'pairs.csv'))))
