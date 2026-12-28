import csv,json,os,subprocess,time,sys,concurrent.futures as cf
from pathlib import Path
q=list(csv.DictReader(open('catalog.csv')))
name=sys.argv[1]
opts=sys.argv[2:]
rows=[r for r in q if r['ds']=='LS' and int(r['rank'])<4 and any(a['status']=='timeout' for a in (json.load(open(x)) for x in Path('exp/pilot').glob(f"LS-{r['size']}-{r['rank']}-ref-*.json")))]
def lane(i):
    cpus=','.join(str(x) for node in [2*i,2*i+1] for x in range(node*48+32,node*48+48,2))
    env=dict(os.environ,OMP_NUM_THREADS='16',OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',GOMP_CPU_AFFINITY=cpus.replace(',',' '))
    for r in rows[i::4]:
        for limit in opts:
            cmd=['taskset','-c',cpus,'./'+name,'exp/LS.bin',r['path'],'16',limit,'9','safe_parallel']
            p=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            print(r['size'],r['rank'],r['q'],limit,p.returncode,p.stdout.decode(errors='replace').splitlines()[-1],flush=True)
with cf.ThreadPoolExecutor(4) as pool:
    list(pool.map(lane,range(4)))
