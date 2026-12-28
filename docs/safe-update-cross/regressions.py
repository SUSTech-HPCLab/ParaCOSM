"""Surface asymmetric timeouts and large regressions, including their repeat behavior."""
from summarize import read,save,key,collapse
from pathlib import Path
import sys

comparisons=[('old16','new16','speed16'),('old32','new32','speed32'),('new16','new32','scale_new')]
metrics=('ms','init','search','write','span_ms','tail')

def scan(rows):
    for r in rows:
        if r['valid']!='ok' or int(r['rank'])<10:continue
        for a,b,tag in comparisons:
            x,y=r[a+'_ms'],r[b+'_ms']
            out={k:r[k] for k in ('ds','size','rank','q','class_rank','kind','leaves','expected_applied','reps')}
            out.update(contrast=tag,first_done=r[a+'_done'],second_done=r[b+'_done'],first_ms=x,second_ms=y)
            if x and not y:
                out['reason']='lost_completion'
            elif x and y and float(y)>1.2*float(x) and float(y)>float(x)+10:
                out.update(reason='slower',extra_ms=float(y)-float(x),factor=float(y)/float(x))
                for m in metrics[1:]:
                    out['extra_'+m]=float(r[b+'_'+m])-float(r[a+'_'+m])
                # span_ms overlaps search and must never count twice.
                out['extra_other']=out['extra_ms']-sum(out['extra_'+m] for m in ('init','search','write','tail'))
                out['largest_increase']=max(('init','search','write','tail','other'),key=lambda m:out['extra_'+m])
            else: continue
            yield out

def report(prefix):
    g=list(scan(read(prefix+'pairs.csv')))
    if Path(prefix+'repeat_pairs.csv').exists():
        repeat=list(scan(read(prefix+'repeat_pairs.csv')))
        index={key(r)+(r['contrast'],):r for r in repeat}
        for x in g:
            if int(x['rank'])<30:
                second=index.get(key(x)+(x['contrast'],))
                x['repeat_flag']=second['reason'] if second else 'not_flagged'
        save(prefix+'repeat_regressions.csv',repeat)
    save(prefix+'regressions.csv',g)
    if Path(prefix+'adverse.csv').exists():
        raw=list(collapse(read(prefix+'adverse.csv'),range(3),6))
        save(prefix+'adverse_pairs.csv',raw)
        by={key(r):r for r in raw}
        a=[]
        for flag in g:
            row=by[key(flag)]
            first,second,tag=next(x for x in comparisons if x[2]==flag['contrast'])
            x,y=row.get(first+'_ms'),row.get(second+'_ms')
            decision=('lost_completion' if x and not y else 'incomplete' if not (x and y) else
                      'slower' if y>1.2*x and y>x+10 else 'not_flagged')
            a.append(dict(ds=row['ds'],size=row['size'],q=row['q'],rank=row['rank'],contrast=tag,initial=flag['reason'],
                          confirmation=decision,first_done=row[first+'_done'],second_done=row[second+'_done'],first_ms=x,second_ms=y))
        save(prefix+'adverse_flags.csv',a)

if __name__=='__main__':
    report(sys.argv[1] if len(sys.argv)>1 else '')
