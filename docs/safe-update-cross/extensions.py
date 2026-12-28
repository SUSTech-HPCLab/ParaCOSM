"""Extra candidate comparisons. These are never substituted into the frozen screen."""
from collections import defaultdict
from pathlib import Path
from summarize import key,read,save,paired,expected,cat,times,stats

def compare(rows,a,b):
    by=defaultdict(dict)
    groups=defaultdict(list)
    for r in rows:
        k=key(r)
        ident=r['binary']+r['t']
        assert ident not in by[k]
        by[k][ident]=r
    for k,g in by.items():
        d,size,rank=k
        row={'input':int(next(iter(g.values()))['input'])}
        for c in (a+'16',a+'32',b+'16',b+'32'):
            obs=g[c]
            if obs['status']=='ok':
                for m in times:
                    row[c+'_'+m]=float(obs[m])
        subsets=['all']
        if cat[k]['valid']=='ok' and rank>=10:
            subsets.append('test')
            subsets.append('test_active' if expected[k] else 'test_empty')
        elif cat[k]['valid']=='non_simple':
            subsets.append('normalized')
        else:
            subsets.append('pilot')
        for sub in subsets:
            for sz in ('all',str(size)):
                groups[d,sub,sz].append(row)
    for (d,sub,sz),data in groups.items():
        out={'ds':d,'group':sub,'size':sz,'n':len(data),'baseline':a,'variant':b}
        for t in ('16','32'):
            x,y=a+t,b+t
            out.update(paired(data,x,y,'speed'+t))
            common=[r for r in data if x+'_ms' in r and y+'_ms' in r]
            for c in (x,y):
                out[c+'_complete']=sum(c+'_ms' in r for r in data)
                if common:
                    for m in ('init','search','write','span_ms'):
                        out[c+'_'+m]=stats.mean(r[c+'_'+m] for r in common)
        out.update(paired(data,b+'16',b+'32','scale_new'))
        yield out

if __name__=='__main__':
    if Path('confirm.csv').exists():
        save('confirm_summary.csv',compare(read('confirm.csv'),'candidatef','bufferf'))
    if Path('later.csv').exists():
        ls=[r for r in read('trials.csv') if r['ds']=='LS']
        extra=list(read('later.csv'))
        save('later_summary.csv',(r for b in ['reff','candidatef'] for r in compare(ls+extra,b,'deferf')))
