from pathlib import Path
import subprocess as sp,sys,os,time,re
W=Path(__file__).resolve().parent
U=W/'src'; B=W/'build'; (B/'chapters').mkdir(parents=True,exist_ok=True)
env=dict(os.environ,BIBINPUTS=str(U)+';',BSTINPUTS=str(U)+';',TEXINPUTS=str(U)+';')
tex=Path('D:/MiKTeX/miktex/bin/x64')
if not tex.exists():print('NO TEX');sys.exit(2)
a=[str(tex/'pdflatex.exe'),'-interaction=nonstopmode','-halt-on-error','-recorder','-output-directory='+str(B),'main.tex']
for i,c in enumerate([a,[str(tex/'bibtex.exe'),'main'],a,a,a]):
 t=time.time()
 r=sp.run(c,cwd=B if i==1 else U,env=env,capture_output=True,timeout=58)
 buf=(r.stdout+r.stderr).decode('utf8','replace')
 (B/f'pass{i}.txt').write_text(buf,encoding='utf8')
 print(i,round(time.time()-t,1),r.returncode,buf[-175:],flush=True)
 if r.returncode:print(buf[-1650:]);sys.exit(1)
print('\n'.join(l for l in buf.splitlines() if any(k in l for k in ['Warning','Overfull','multiply','undefined'])))
