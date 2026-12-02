"""Build the full working dissertation without replacing a submission PDF."""
from pathlib import Path
import os,subprocess,json,sys,hashlib,tempfile,shutil,re

notes=Path(__file__).resolve().parent
dissertation=notes.parents[1]
out=Path(tempfile.mkdtemp(prefix='build_dissertation_handoff_'))
(out/'chapters').mkdir()
env=os.environ.copy()
env['BIBINPUTS']=str(dissertation/'Final')+os.pathsep
env['BSTINPUTS']=str(dissertation/'Final')+os.pathsep
preferred=Path(r'D:\MiKTeX\miktex\bin\x64')
def tool(name):
 candidate=preferred/(name+'.exe')
 found=str(candidate) if candidate.exists() else shutil.which(name)
 if not found:raise SystemExit('Missing installed LaTeX tool: '+name)
 return found
latex=[tool('pdflatex'),'-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory='+str(out),'main.tex']
stages=[('latex1',latex),('bibtex',[tool('bibtex'),'main']),('latex2',latex),('latex3',latex),('latex4',latex)]
results=[]
print('Output:',out,flush=True)
for name,args in stages:
 r=subprocess.run(args,cwd=out if name=='bibtex' else dissertation/'Final',env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 (out/(name+'.txt')).write_bytes(r.stdout)
 print(name,r.returncode,flush=True);results.append({'stage':name,'exit':r.returncode})
 if r.returncode:
  print(r.stdout.decode('utf-8',errors='replace')[-4200:]);sys.exit(r.returncode)
log=(out/'main.log').read_text(encoding='utf-8',errors='replace')
notices=[line for line in log.splitlines() if re.search(r'^!|\bwarning:|undefined references|undefined citations|overfull|underfull|rerun to get',line,re.I)]
data={'stages':results,'notices':notices,'pdf':str(out/'main.pdf'),'sha256':hashlib.sha256((out/'main.pdf').read_bytes()).hexdigest()}
(out/'build_result.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
print(json.dumps(data,indent=2))
