from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
by_cpu=[['8v/Q_28','8v/Q_43'],['8v/Q_58','8v/Q_62'],['8v/Q_24','8v/Q_27'],['8v/Q_14','8v/Q_8']]
def lane(i):
    for trial in range(1,4):
        for k,q in enumerate(by_cpu[i]):
            runs=['old','viewonly','new','twokey','rescan']
            j=(trial+k+i)%len(runs)
            for t in ([16,32] if (trial+i+k)%2 else [32,16]):
                for exe in runs[j:]+runs[:j]:
                    stem=q.replace('/','')+'-'+str(t)+'-'+str(trial)+'-'+exe
                    log=Path('controls')/(stem+'.log')
                    with open(log,'w') as f:
                        subprocess.run(['./bench',exe,'az/'+q,str(t),'safe_parallel',str(i*2)],stdout=f,stderr=subprocess.STDOUT,check=True)
                    assert 'span_ms=' in log.read_text()
                    print(stem,flush=True)
if __name__=='__main__':
    Path('controls').mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as group:list(group.map(lane,range(4)))
