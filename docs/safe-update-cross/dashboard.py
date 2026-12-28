"""Offline, dependency-free rendering of the file-level comparison."""
import csv
from pathlib import Path
import json
import sys
import xml.etree.ElementTree as et

root=Path(__file__).resolve().parent
prefix=sys.argv[1] if len(sys.argv)>1 else ''
names=dict(AZ='Amazon',LJ='LiveJournal',LS='LSBench',OK='Orkut-R')

def parse(x):
    if x=='':return None
    try:return int(x)
    except ValueError:
        try:return float(x)
        except ValueError:return x

keys='ds size rank q valid class_rank kind edges_q leaves input applied expected_applied pos changed all_changes_at_cap'.split()
keys += [a+'_'+m for a in ('old16','old32','new16','new32') for m in ('ms','init','search','write','span_ms')]
rows=[[parse(r[k]) for k in keys] for r in csv.DictReader(open(prefix+'pairs.csv'))]
payload=json.dumps(dict(keys=keys,rows=rows,names=names),ensure_ascii=False,separators=(',',':')).replace('<', r'\u003c')
template=(root/'dashboard.html.in').read_text()
Path(prefix+'Cross.html').write_text(template.replace('__DATA__',payload).replace('__VERSION__','0bbce27 → bd38f98'))

summary={(r['ds'],r['size']):r for r in csv.DictReader(open(prefix+'summary.csv')) if r['group']==('simple' if prefix else 'test')}
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="996" viewBox="0 0 1180 996" role="img" aria-labelledby="title desc">',
     '<title id="title">Safe Update across datasets and query sizes</title>',
     '<desc id="desc">Completion within six seconds at 32 threads, paired time ratio and candidate scaling by query size.</desc>',
     '<rect width="1180" height="996" fill="#f6f7f5"/>',
     '<style>text{font-family:Inter,system-ui,sans-serif;fill:#19373b;font-variant-numeric:tabular-nums}</style>']
def text(x,y,s,size=15,color='#19373b',bold=450,anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}" style="fill:{color}" text-anchor="{anchor}">{s}</text>')
def rect(x,y,w,h,c,r=2):
    svg.append(f'<rect x="{x}" y="{y}" width="{w:.2f}" height="{h}" rx="{r}" fill="{c}"/>')
def speed(x,y,z):
    if z:text(x,y,f'{float(z):.2f}×',16,'#086b60' if float(z)>=1 else '#ab4528',650,'end')
    else:text(x,y,'—',16,anchor='end')
text(40,46,'Safe Update   /   Query size and dataset',27,bold=700)
text(40,77,'Full insertion streams   ·   '+('Pilot' if prefix else 'Held-out connected simple queries')+'   ·   6 s per run   ·   0bbce27 vs bd38f98',16,'#506c70')
rect(40,102,15,9,'#7b8f9e')
text(65,112,'Reference 32T',14)
rect(225,102,15,9,'#008773')
text(250,112,'Candidate 32T',14)
text(1136,112,'Ratios use sums of paired times only. Higher is faster.',14,'#506c70',anchor='end')
for idx,(d,name) in enumerate(names.items()):
    x=32+(idx%2)*568
    y=134+(idx//2)*387
    rect(x,y,550,369,'#fff',12)
    text(x+20,y+35,name,21,bold=720)
    text(x+528,y+34,summary[d,'all']['n']+' queries',14,'#506c70',anchor='end')
    for k,label in [(20,'Size'),(82,'Completed / total'),(402,'Old / new'),(528,'16T / 32T')]:
        text(x+k,y+68,label,13,'#516e72',600,'end' if k>=402 else 'start')
    for i,n in enumerate(['6','7','8','9','10','all']):
        r=summary[d,n]
        yy=y+100+i*46
        if n=='all':rect(x+12,yy-24,526,41,'#edf5f2',6)
        text(x+20,yy+3,n+'v' if n!='all' else 'All',15,bold=620)
        for offset,version,col in [(-12,'old','#7b8f9e'),(3,'new','#008773')]:
            k=int(r[version+'32_complete'])
            total=int(r['n'])
            rect(x+82,yy+offset,126,8,'#e6eced')
            rect(x+82,yy+offset,126*k/total,8,col)
            text(x+219,yy+offset+9,f'{k} / {total}',12,'#3d5a5f')
        speed(x+402,yy+3,r['speed32_ratio'])
        speed(x+528,yy+3,r['scale_new_ratio'])
text(40,933,'Old / new compares 32 threads. 16T / 32T compares the candidate at the two thread counts.',15)
text(40,960,'Orkut-R reverses verified deletions. Pair counts differ by column. LSBench includes streams with no relevant updates.',14,'#506c70')
svg.append('</svg>')
result='\n'.join(svg)
et.fromstring(result)
Path(prefix+'overview.svg').write_text(result+'\n')
