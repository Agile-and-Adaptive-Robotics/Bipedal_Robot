from pathlib import Path
import re,sys,collections,zipfile,subprocess as sp
sys.path.append('D:/Anaconda/Lib/site-packages')
import pymupdf as fitz
W=Path(__file__).parent; f=W/'build/main.pdf'; d=fitz.open(f)
print('total',len(d))
print([(s[:17],p) for l,s,p in d.get_toc() if l==1])
j=next(p for l,s,p in d.get_toc() if l==1 and 'introduction' in s.lower())-1
print(j,'bad links',sum(1 for p in d for x in p.get_links() if x['kind']==fitz.LINK_GOTO and x.get('page',-1)<0))
aux='\n'.join(p.read_text('utf8') for p in (W/'build/chapters').glob('*.aux'))
for k in ['tab:sns_capability','tab:sns_model_configurations','fig:li_circuit','fig:app_millard_hill','fig:li_motor_force','fig:li_joint_overlay','tab:li_ground_weights','tab:app_combined_ground','fig:axon_knee_comparison']:
 g=re.search(r'\\newlabel\{'+k+r'\}\{\{[^}]*\}\{([0-9]+)\}',aux)
 if g:
  i=j+int(g[1]); print(k,i)
  p=d[i-1];p.get_pixmap(matrix=fitz.Matrix(1.0,1.0)).save(W/(k.split(':')[1]+'.png'))
d[2].get_pixmap().save(W/'abstract.png')
print('first',d[2].get_text()[-75:],d[3].get_text()[:42])
out=W/'psu';out.mkdir(exist_ok=True)
original=(W.parent/'dec14_review/formatcheck.py').read_text(encoding='utf8')
exec('import numpy as np, csv\n'+original[original.index('rnum='):original.index("print('top'")].replace("rnum=\"i ii iii iv v vi vii viii ix x xi xii xiii xiv xv xvi xvii xviii\"","rnum=\"i ii iii iv v vi vii viii ix x xi xii xiii xiv xv xvi xvii xviii xix xx xxi xxii xxiii xxiv\"").replace('i<=20','i<=j').replace('str(i-20)','str(i-j)'))
print('missing texts',[(i+1,p.get_text().strip()[:50]) for i,p in enumerate(d) if len(p.get_text().strip())<10][:8])
