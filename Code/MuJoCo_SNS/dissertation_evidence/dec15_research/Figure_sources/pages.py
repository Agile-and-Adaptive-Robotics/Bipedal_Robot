from pathlib import Path
import re,sys
sys.path.append('D:/Anaconda/Lib/site-packages')
import pymupdf as fitz
w=Path(__file__).parent
d=fitz.open(w/'build/main.pdf')
j=next(p for l,s,p in d.get_toc() if l==1 and 'introduction' in s.lower())-1
aux='\n'.join(p.read_text('utf8') for p in (w/'build/chapters').glob('*.aux'))
keys='fig:sns_design_fit_workflow fig:li_circuit fig:design_workflow fig:knee_dynamometer fig:app_research_toolchain sec:fw_kickflip sec:app_timing sec:app_editor_capabilities fig:sns_reflex_current fig:knee_currents fig:knee_vasti fig:knee_stretch fig:elbow_reflex_network fig:sns_beverage_current fig:w2l_knee_motor tab:w2l108 fig:spike_circuits tab:sns_runtime'.split()
sheet=fitz.open()
for n,k in enumerate(keys):
 r=re.search(r'\\newlabel\{'+k+r'\}\{\{([^}]*)\}\{([0-9]+)\}',aux)
 if not r:print(k,'missing');continue
 i=int(r[2]); print(k,r[1],i,j+i)
 if n%6==0: p=sheet.new_page(width=3*316,height=2*406)
 x=(n%3)*316;y=(n%6//3)*406
 p.show_pdf_page(fitz.Rect(x+4,y+4,x+310,y+400),d,j+i-1)
for i,p in enumerate(sheet):
 p.get_pixmap().save(w/('sheet'+str(i)+'.png'))
print('bookmarks with skipped headings',re.findall(r'\\numberline \{[\w.]*\.0\.[\w.]*\}',(w/'build/main.toc').read_text()))
print('gaps',[(i+1,len(p.get_text())) for i,p in enumerate(d) if len(p.get_text().strip())<135 and i>300])

