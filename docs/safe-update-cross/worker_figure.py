"""Compare normalized owner finish-time distributions under a common write schedule."""
from collections import defaultdict
from summarize import read,stats
from pathlib import Path
from xml.etree import ElementTree
import math

names=['equalsyncf','queuessyncf','sharingsyncf']
labels=['Static ranges','Queue stealing','Queues + subtree sharing']
colors=['#a9502c','#3359a4','#007764']
raw=list(read('synced.csv'))
by=defaultdict(dict)
for r in read('synced_summary.csv'):
    if r['finished']=='3':
        by[int(r['size']),int(r['rank'])][r['binary']]=r
keep=sorted(k for k in by if len(by[k])==3)
dist=defaultdict(list)
for r in raw:
    if (int(r['size']),int(r['rank'])) in keep:
        z=list(map(float,r['load_ms'].split(',')))
        dist[r['binary']].extend(t/max(z) for t in z)
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="565" viewBox="0 0 1120 565" role="img">',
   '<title>LiveJournal worker finish times and paired search speedup</title>',
   '<rect width="1120" height="565" fill="#f7f8f4"/>',
   '<style>text{font-family:Inter,system-ui,sans-serif;font-variant-numeric:tabular-nums}</style>']
def text(x,y,val,sz=14,color='#163c40',anc='start',wt=470):
    s.append(f'<text x="{x}" y="{y}" text-anchor="{anc}" font-weight="{wt}" font-size="{sz}" fill="{color}">{val}</text>')
def line(x,y,u,v,c='#d5dfdb',w=1):
    s.append(f'<path d="M{x} {y}L{u} {v}" stroke="{c}" stroke-width="{w}"/>')
text(32,40,'LiveJournal    /    Search load balance',24,wt=680)
text(32,70,f'32 cores on four sockets   ·   {len(keep)} pilot queries   ·   3 trials per query   ·   identical post-search write schedule',15)
for j,l in enumerate(labels):
    x=32+285*j
    line(x,103,x+24,103,colors[j],4)
    text(x+32,108,l,15,colors[j],wt=650)
text(32,153,'Fraction of workers finished',17,wt=680)
text(591,153,'Search speedup over static ranges',17,wt=680)
for i in range(6):
    y=460-i*56
    x=85+i*86
    line(85,y,515,y)
    line(x,180,x,460)
    text(73,y+5,str(i*20)+'%',anc='end')
    text(x,484,f'{i/5:.1f}',anc='middle')
for j,b in enumerate(names):
    z=sorted(dist[b])
    assert len(z)==len(keep)*96
    curve=['M85 460']
    for i,v in enumerate(z,1):
        curve.append(f'H{85+430*v:.2f}V{460-280*i/len(z):.2f}')
    s.append(f'<path d="{"".join(curve)}" fill="none" stroke="{colors[j]}" stroke-width="2.7"/>')
text(300,510,'Time divided by last owner finish',anc='middle')
vals=[[float(by[k][names[0]]['search'])/float(by[k][b]['search']) for b in names] for k in keep]
limit=max(2,math.ceil(max(map(max,vals))*2)/2)
for i in range(1,int(limit*2)+1):
    x=725+(i/2)*266/limit
    line(x,177,x,460,'#859992' if i==2 else '#d5dfdb',2 if i==2 else 1)
    text(x,484,f'{i/2:.1f}×',anc='middle')
for i,k in enumerate(keep):
    y=180+280*(i+.5)/len(keep)
    text(591,y+5,str(k[0])+'v / '+by[k][names[0]]['q'])
    for j in (1,2):
        v=vals[i][j]
        yy=y+(j-1.5)*9
        line(725,yy,725+266*v/limit,yy,colors[j],6)
    text(1084,y+5,f'{vals[i][2]:.2f}×',14,colors[2],'end',650)
text(32,546,'Finish time ends before assisting other owners. Each curve pools all workers. Bars use per-file mean search times.',14,'#4b6867')
s.append('</svg>')
doc='\n'.join(s)+'\n'
ElementTree.fromstring(doc)
Path('balance.svg').write_text(doc)
