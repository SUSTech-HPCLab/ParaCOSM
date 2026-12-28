"""Plot six CPU counts using one fixed set of fully completed LiveJournal inputs."""
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree
from summarize import read,key
from math import log2,ceil

by=defaultdict(dict)
threads=[1,8,16,32,64,128]
for r in read('scale.csv'):
    row=by[key(r)]
    if r['status']=='ok':
        row[int(r['t'])]=float(r['ms'])
common={k:g for k,g in by.items() if len(g)==len(threads)}
assert common
summary=list(read('scale_summary.csv'))
ratio=[float(r['common_speed']) for r in summary]
for i,t in enumerate(threads):
    assert abs(sum(g[1] for g in common.values())/sum(g[t] for g in common.values())-ratio[i])<1e-5
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="530" viewBox="0 0 1030 530" role="img">',
   '<title>LiveJournal strong scaling on a fixed intersection of files</title>',
   '<rect width="1030" height="530" fill="#f7f8f4"/>',
   '<style>text{font-family:Inter,system-ui,sans-serif;font-variant-numeric:tabular-nums}</style>']
def label(x,y,val,sz=14,color='#19373b',anc='start',wt=450):
    s.append(f'<text x="{x}" y="{y}" text-anchor="{anc}" font-weight="{wt}" font-size="{sz}" fill="{color}">{val}</text>')
def path(points,color='#d5dfdb',w=1,alpha=1):
    pairs=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
    s.append(f'<polyline fill="none" points="{pairs}" stroke="{color}" stroke-width="{w}" opacity="{alpha}"/>')
label(32,43,'LiveJournal   /   Strong scaling of Safe Update',24,wt=700)
label(32,73,f'Candidate bd38f98   ·   full streams   ·   60 s deadline   ·   {len(common)} of {len(by)} files completed at all six thread counts',16)
def x(t):return 80+94*log2(t)
def y(a):return 408-39*log2(a)
for i in range(8):
    yy=y(2**i)
    path([(80,yy),(738,yy)])
    label(68,yy+5,f'{2**i}×',anc='end')
for j,t in enumerate(threads):
    path([(x(t),135),(x(t),408)])
    label(x(t),434,t,anc='middle')
label(390,459,'Physical threads',15,anc='middle')
label(79,114,'Speedup over one thread',16,wt=630)
path([(80,408),(738,135)],'#99a4a2',1.5)
for g in common.values():
    path([(x(t),y(g[1]/g[t])) for t in threads],'#6e8eac',1.7,.66)
path([(x(t),y(r)) for t,r in zip(threads,ratio)],'#007764',3.4)
for t,r in zip(threads,ratio):
    s.append(f'<circle cx="{x(t)}" cy="{y(r)}" r="4" fill="#007764"/>')
label(819,118,'Threads',13,anc='middle')
label(963,118,'Speedup',13,anc='end')
for j,t in enumerate(threads):
    label(819,155+35*j,t,16,anc='middle')
    label(963,155+35*j,f'{ratio[j]:.2f}×',16,'#007764','end',680)
for j,(name,color) in enumerate([('Ratio of sums','#007764'),('Individual files','#6e8eac'),('Linear','#99a4a2')]):
    yy=370+27*j
    path([(788,yy),(818,yy)],color,3)
    label(830,yy+5,name)
label(32,499,'Both axes use a log scale. Child processes run one at a time. Each point uses the same files, including the one-thread baseline.',14,'#496066')
s.append('</svg>')
doc='\n'.join(s)+'\n'
ElementTree.fromstring(doc)
Path('scaling.svg').write_text(doc)
