"""Compare the entire applied-update sequence in isolated trial processes."""
import csv, hashlib, re, os, subprocess, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

catalog=list(csv.DictReader(open("catalog.csv")))
a,b,rank_lo,rank_hi=sys.argv[1:5]
prefixes=[int(x) for x in sys.argv[5:]]
tasks=[(r,n) for r in catalog for n in prefixes if int(rank_lo)<=int(r['rank'])<int(rank_hi)
       and r['valid']=='ok' and r['ds'] in os.getenv('DATASETS','AZ,LJ,LS,OK').split(',')]
folder=Path('exp')/('traces-'+b)
folder.mkdir(exist_ok=True)
def lane(k):
    cpus=','.join(str(x) for node in [2*k,2*k+1] for x in range(node*48+32,node*48+48,2))
    for r,n in tasks[k::4]:
        ds,size,rank=r['ds'],r['size'],r['rank']
        file=folder/f'{ds}-{size}-{rank}-{n}.csv'
        if file.exists():continue
        data=[]
        for exe in (a,b):
            trace=folder/f'temp-{k}'
            trace.unlink(missing_ok=True)
            env=dict(os.environ,OMP_NUM_THREADS='16',OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',GOMP_CPU_AFFINITY=cpus.replace(',',' '),PCSM_SAFE_TRACE=str(trace))
            cmd=['taskset','-c',cpus,'./'+exe,'exp/'+ds+'.bin',r['path'],'16',str(n),os.getenv('CAP','8'),'safe_parallel']
            p=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
            status='ok' if not p.returncode else ('timeout' if p.returncode==-14 else 'error'+str(p.returncode))
            count,digest,pos='','',''
            if status=='ok':
                raw=trace.read_bytes()
                count=raw.count(b'\n')
                digest=hashlib.sha256(raw).hexdigest()
                out=dict(re.findall(r'(\w+)=(\d+)',p.stdout.decode(errors='replace')))
                pos=out['pos']
                assert int(out['applied'])==count
                if count:assert int(raw.splitlines()[-1].split()[1])==int(pos)
            trace.unlink(missing_ok=True)
            data.append([status,count,pos,digest])
        result='equal' if data[0]==data[1] and data[0][0]=='ok' else ('mismatch' if data[0][0]==data[1][0]=='ok' else 'incomplete')
        vals=[ds,size,rank,r['q'],n,a,b,result]+data[0]+data[1]
        print(file.name,result,flush=True)
        with file.open('w') as f:csv.writer(f,lineterminator='\n').writerow(vals)
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lane,range(4)))
