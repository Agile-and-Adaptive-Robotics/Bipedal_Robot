from pathlib import Path
import os,sys,json,subprocess,concurrent.futures,time,threading
R=Path(__file__).resolve().parent.parent
spec=Path(sys.argv[1]);cases=json.loads(spec.read_text());status={};lock=threading.Lock()
def one(c):
 p=R/'runs'/c['name']
 if p.with_suffix('.json').exists():return
 s=json.loads(Path(c['base']).read_text());o=s['run_options'].copy();o.update(c.get('overrides',{}));o['output']=str(p)
 p.with_suffix('.options.json').write_text(json.dumps({'base':c['base'],'overrides':c.get('overrides',{}),'run_options':o},indent=2))
 cmd=[sys.executable,str(R/'source'/c.get('runner','control_smooth.py'))]
 for k,v in o.items():
  if v is None or v is False:continue
  cmd.append('--'+k.replace('_','-'))
  if v is not True:cmd.append(str(v))
 env=os.environ.copy();env['CONDA_PREFIX']=str(Path(sys.executable).parent)
 with p.with_suffix('.console.txt').open('w')as f:
  pr=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
  with lock:status[c['name']]={'state':'running','pid':pr.pid};spec.with_suffix('.status.json').write_text(json.dumps(status,indent=2))
  try:code=pr.wait(timeout=450)
  except subprocess.TimeoutExpired:pr.kill();code=-1
 a=json.loads(p.with_suffix('.json').read_text())if code==0 else{}
 with lock:status[c['name']]={'state':'done','code':code,'failed':a.get('failed','process failure'if code else None),'duration':a.get('duration_simulated_s'),'wall_s':a.get('wall_s')};spec.with_suffix('.status.json').write_text(json.dumps(status,indent=2))
 print(c['name'],status[c['name']],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(one,cases))
