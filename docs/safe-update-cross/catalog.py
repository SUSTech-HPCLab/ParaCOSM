import csv,hashlib,sys
from pathlib import Path
def digest(p):
    return hashlib.sha256(('pcsm-cross-v1/'+str(p)).encode()).hexdigest()
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('ds size rank split q kind vlabels elabels m valid path sha256'.split())
for ds,root in zip(['AZ','LJ','LS','OK'],['amazon/AZ','livejournal/LJ','lsbench/lsbench_x1/random_walk','orkut/query_graphs']):
    for n in range(6,11):
        r=Path('data')/root
        if ds=='OK':
            chosen=[p for name,count in [('tree',34),('sparse',33),('dense',33)]
                    for p in sorted((r/f'{name}_{n}').glob('Q_*'),key=digest)[:count]]
        elif ds=='LS':
            chosen=list((r/f'{n}_self').glob('*/Q_*'))
        else:
            chosen=list((r/f'{n}v').glob('Q_*'))
        assert len(chosen)==100,(ds,n,len(chosen))
        for i,p in enumerate(sorted(chosen,key=digest)):
            raw=p.read_bytes()
            lines=[x.split() for x in raw.decode().splitlines() if x.strip()]
            v=[int(x[2]) for x in lines if x[0]=='v']
            e=[int(x[3]) for x in lines if x[0]=='e']
            pairs=[tuple(sorted(map(int,x[1:3]))) for x in lines if x[0]=='e']
            seen={0}
            for _ in range(n):
                for x,y in pairs:
                    if x in seen or y in seen: seen.update((x,y))
            valid='ok'
            if len(v)!=n or seen!=set(range(n)):valid='disconnected'
            elif len(set(pairs))<len(pairs) or any(x==y for x,y in pairs):valid='non_simple'
            kind=p.parent.name.split('_')[0] if ds in ('LS','OK') else ('tree' if len(e)==n-1 else 'cyclic')
            w.writerow([ds,n,i,'pilot' if i<10 else 'test',p.name,kind,len(set(v)),len(set(e)),len(e),valid,p,hashlib.sha256(raw).hexdigest()])
