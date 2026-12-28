import csv,os,subprocess,sys,time,hashlib,json,re,itertools,concurrent.futures as cf
from pathlib import Path
out,names,dslist,ranks,ts,seconds,limit,reps=sys.argv[1:]
out=Path('exp')/out
out.mkdir(parents=True,exist_ok=True)
lo,hi=map(int,ranks.split(':'))
rows=[r for r in csv.DictReader(open('catalog.csv')) if r['valid'] in ('ok','non_simple') and r['ds'] in dslist.split(',') and lo<=int(r['rank'])<hi and r['size'] in os.getenv('SIZES','6,7,8,9,10').split(',')]
def hashkey(r):
    return hashlib.sha256(('order'+r['path']).encode()).hexdigest()
rows.sort(key=lambda r:(int(r['rank']),hashkey(r)))
cpusets=list(map(int,os.getenv('LANES','0,2,4,6').split(',')))
hashes={n:hashlib.sha256(Path(n.split('/')[0]).read_bytes()).hexdigest() for n in names.split(',')}
def run(node,r,rep,name,t):
    ds=r['ds']
    binary,_,mode=name.partition('/')
    mode=mode or 'safe_parallel'
    output=out/f"{ds}-{r['size']}-{r['rank']}-{name.replace('/','_')}-{t}-{rep}.json"
    if output.exists():
        prev=json.loads(output.read_text())
        assert (prev['exe'],prev['sha256'],prev['cap'],prev['limit'])==(hashes[name],r['sha256'],seconds,limit)
        return
    cpus=','.join(str((node+i//16)*48+(i%16)*2) for i in range(int(t)))
    env=dict(os.environ,OMP_NUM_THREADS=t,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',GOMP_CPU_AFFINITY=cpus.replace(',',' '))
    for k in ['OMP_WAIT_POLICY','GOMP_SPINCOUNT','PCSM_SAFE_VERIFY','PCSM_SAFE_TRACE','OMP_PLACES','OMP_THREAD_LIMIT']:env.pop(k,None)
    # libgomp binds the process's initial thread before main. A
    # Taskflow pool would inherit just CPU 0 of the mask. Let it use
    # the entire taskset, still restricted to the same physical cores.
    if mode.startswith('safe_tf'):
        env.pop('GOMP_CPU_AFFINITY',None)
        env['OMP_PROC_BIND']='FALSE'
    cmd=['taskset','-c',cpus,'./'+binary,'exp/'+ds+'.bin',r['path'],t,limit,seconds,mode]
    a=time.monotonic()
    try:
        p=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=int(seconds)+90)
        msg=p.stdout.decode(errors='replace')
        status='ok' if p.returncode==0 and 'DONE ' in msg else ('timeout' if p.returncode==-14 and 'READY ' in msg else 'error'+str(p.returncode))
    except subprocess.TimeoutExpired:
        msg='';status='watchdog'
    record=dict(r,rep=rep,binary=binary,exe=hashes[name],mode=mode,t=t,node=node,limit=limit,cap=seconds,status=status,wall=round(time.monotonic()-a,5))
    for line in msg.splitlines():
        if line.startswith(('READY ','DONE ','Parallel ','Safe windows=')):
            record.update(re.findall(r'(\w+)=([^ ]+)',line))
    if status not in ('timeout','ok'):record['error']=msg[-500:]
    output.with_suffix('.tmp').write_text(json.dumps(record))
    output.with_suffix('.tmp').rename(output)
    print(output.name,status,record.get('ms',''),record.get('pos',''),flush=True)
def lane(i):
    for j,r in enumerate(rows[i::len(cpusets)]):
        for rep in range(int(reps)):
            order=list(itertools.product(names.split(','),ts.split(',')))
            if (j+i+rep)%2:order.reverse()
            for name,t in order:run(cpusets[i],r,rep,name,t)
with cf.ThreadPoolExecutor(len(cpusets)) as pool:
    list(pool.map(lane,range(len(cpusets))))
