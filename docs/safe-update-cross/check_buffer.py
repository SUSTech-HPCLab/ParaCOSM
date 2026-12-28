"""Compare the typed row buffer with a direct wedge oracle, including overflow."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

def check(exe):
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        (root/'q').write_text('v 0 0\nv 1 1\nv 2 2\ne 0 1 1\ne 0 2 65\n')
        # Both edge types and a distractor hash to the same bit. Choose
        # non-contiguous vertex IDs so the verifier has to walk empty rows.
        for n in (0,1,31,32,33,127):
            vertices=['v 0 0','v 2 0','v 405 2']
            base=[]
            stream=[]
            for k in range(160):
                label=1+k%2
                u=2*k+5
                vertices.extend((f'v {u} {label}', f'v {u+1} {label}'))
                e=1 if label==1 else 65
                if k<n:
                    base.append(f'e 0 {u} {e}')
                base.append(f'e 0 {u+1} 129')
                if n<=k<n+8:
                    stream.extend(((0,u,e),(2,u+1,129),(u,0,e)))
            (root/'g').write_text('\n'.join(vertices+base)+'\n')
            (root/'u').write_text(''.join(f'e {a} {b} {c}\n' for a,b,c in stream))
            left,right=(n+1)//2,n//2
            start=left*right
            expected=[]
            for i,(a,b,c) in enumerate(stream):
                if a!=0:continue
                left+=int(c==1)
                right+=int(c==65)
                expected.append(f'{i} {left*right-start} 0')
            trace=root/'trace'
            for t in (16,32):
                for verify in (False,True):
                    env=dict(os.environ,PCSM_SAFE_TRACE=str(trace),OMP_WAIT_POLICY='PASSIVE')
                    env.pop('PCSM_SAFE_VERIFY',None)
                    if verify: env['PCSM_SAFE_VERIFY']='1'
                    cmd=[exe,'-q',root/'q','-d',root/'g','-u',root/'u','-a','parallel_graphflow',
                         '-m','safe_parallel','-t',str(t),'--auto-tuning','0','--report-initial','0']
                    log=subprocess.check_output(cmd,text=True,env=env,timeout=60)
                    assert trace.read_text().splitlines()==expected,(n,t,verify,log,trace.read_text(),expected)
                    assert not verify or 'Verified graph edges=' in log
    print('24 typed wedge cases passed, including holes, collisions, reverse duplicates, 31/32/33 and overflow')

if __name__=='__main__':
    check(sys.argv[1])
