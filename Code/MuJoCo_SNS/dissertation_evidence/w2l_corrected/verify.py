"""Spawn a separate interpreter per retained recording. Check every array including inputs and reaction loads."""
from pathlib import Path
import sys,os,subprocess,concurrent.futures,json
D=Path(__file__).resolve().parent
def fresh(tag):
 result=D/'runs'/(tag+'.check')
 if result.exists():
    prior=json.loads(result.read_text())
    if prior['tag']!=tag or not prior['exact'] or not (D/'runs'/('verify_'+tag+'.npz')).is_file():
        raise ValueError('Review prior verification before retrying '+tag)
    print('Already verified, skipping '+tag,flush=True)
    return
 p=subprocess.run([sys.executable,'-B',str(D/'verify.py'),'--worker',tag],capture_output=True,text=True,cwd=D)
 if p.returncode:print(p.stdout,p.stderr,flush=True);p.check_returncode()
 print(p.stdout.strip(),flush=True)
def one(tag):
 import run,plane,numpy as np
 c=json.loads((run.runs/(tag+'.json')).read_text())
 args=c['settings']
 assert args['tag']==tag
 engine=plane if c.get('planar') else run
 args['tag']='verify_'+tag
 dest=run.runs/(args['tag']+'.npz')
 assert not dest.exists(),dest
 r=engine.run(**args)
 with np.load(run.runs/(tag+'.npz')) as a,np.load(dest) as b:
    diff=[j for j in a.files if j not in b.files or not np.array_equal(a[j],b[j])]
    assert sorted(a.files)==sorted(b.files)
    report=dict(tag=tag,process_id=os.getpid(),array_count=len(a.files),diff=diff,reason=r['reason'],seconds=r['completed_s'],exact=not diff)
 (run.runs/(tag+'.check')).write_text(json.dumps(report))
 run.check('Fresh '+tag+' exact = '+str(not diff)+' differing '+str(diff))
 if diff:raise ValueError(diff)
if __name__=='__main__':
 for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
 if sys.argv[1]=='--worker':one(sys.argv[2])
 else:
    with concurrent.futures.ThreadPoolExecutor(6) as pool:list(pool.map(fresh,sys.argv[1:]))
