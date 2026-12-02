from pathlib import Path
import pymupdf as f,shutil,json,hashlib
D=Path(r'D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation');N=D/'Notes/revision_20261123/figure_audit';records=[]
# C2: keep tick values and centers, remove redundant zeros that made adjacent labels touch.
dst=D/'Figures/94-AppendixC/direct_route_contact_detail.pdf';orig=dst.parent/'Components/crop_cleanup'/dst.name;orig.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(dst,orig)if not orig.exists()else None;d=f.open(orig);p=d[0];changes=[];fontfile=r'C:\Windows\Fonts\arial.ttf';font=f.Font(fontfile=fontfile)
for b in p.get_text('rawdict')['blocks']:
 for l in b.get('lines',[]):
  for s in l['spans']:
   if 'chars'not in s:continue
   text=''.join(c['c']for c in s['chars']);bbox=f.Rect(s['bbox'])
   if text=='−0.20':
    changes.append({'old':text,'new':'−0.2','center':bbox.x0+bbox.width/2,'baseline':s['origin'][1],'font_pt':s['size'],'bbox':list(bbox)})
   elif text=='0.000.15':
    assert len(s['chars'])==8
    for start,end,old,new in [(0,4,'0.00','0'),(4,8,'0.15','0.15')]:
     rr=f.Rect(s['chars'][start]['bbox'])
     for c in s['chars'][start+1:end]:rr|=f.Rect(c['bbox'])
     changes.append({'old':old,'new':new,'center':rr.x0+rr.width/2,'baseline':s['origin'][1],'font_pt':s['size'],'bbox':list(rr)})
   else:continue
   p.add_redact_annot(bbox,fill=(1,1,1))
assert len(changes)==12,len(changes);p.apply_redactions(images=0,graphics=0,text=0)
for c in changes:
 x=c['center']-font.text_length(c['new'],fontsize=c['font_pt'])/2;p.insert_text((x,c['baseline']),c['new'],fontsize=c['font_pt'],fontname='ArialTick',fontfile=fontfile,color=(0,0,0))
d.subset_fonts();d.save(dst,garbage=4,deflate=True);records.append({'asset':'94-AppendixC/direct_route_contact_detail.pdf','changes':changes,'numeric_values_and_tick_centers_unchanged':True})
# 6.12: keep the native render, place house-style vector headings over its old heading band.
R=D/'Figures/60-sns';png=R/'Components/crop_cleanup/cad_supported.png';pix=f.Pixmap(png);w,h=pix.width,pix.height;pagew=468;pageh=pagew*h/w;new=f.open();q=new.new_page(width=pagew,height=pageh);q.insert_image(q.rect,filename=png)
for i,title in [(0,'(A) Sagittal view'),(1,'(B) Oblique view')]:
 x=int((i+.25)*w/2);sample=pix.pixel(x,2);fill=tuple(v/255 for v in sample[:3]);q.draw_rect(f.Rect(i*pagew/2,0,(i+1)*pagew/2,24),color=None,fill=fill);q.insert_text((i*pagew/2+8,16),title,fontsize=11.2,fontname='ArialHeading',fontfile=r'C:\Windows\Fonts\arialbd.ttf',color=(.15,.15,.15))
new.subset_fonts();new.save(R/'cad_supported.pdf',garbage=4,deflate=True);new.close();records.append({'asset':'60-sns/cad_supported.pdf','native_render_source':str(png),'native_image_sha256':hashlib.sha256(png.read_bytes()).hexdigest(),'headings':['(A) Sagittal view','(B) Oblique view'],'heading_asset_font_pt':11.2})
p=D/'Final/chapters/60-sns.tex';t=p.read_text(encoding='utf-8');assert '{cad_supported.png}'in t or '{cad_supported.pdf}'in t;t=t.replace('{cad_supported.png}','{cad_supported.pdf}',1);p.write_text(t,encoding='utf-8')
p=R/'cad_supported.alt.txt';t=p.read_text(encoding='utf-8').strip();t+=(' Bold panel headings identify (A) the sagittal view and (B) the oblique view.\n' if 'Bold panel headings identify' not in t else '\n');p.write_text(t,encoding='utf-8')
(N/'VISUAL_REPAIRS_MANIFEST.json').write_text(json.dumps(records,indent=2),encoding='utf-8');shutil.copy2(Path(__file__),N/'fix_final_figure_details.py') if Path(__file__).resolve() != (N/'fix_final_figure_details.py').resolve() else None
for rel in ['94-AppendixC/direct_route_contact_detail.pdf','60-sns/cad_supported.pdf']:
 doc=f.open(D/'Figures'/rel);doc[0].get_pixmap(matrix=f.Matrix(1.7,1.7)).save(N/('repaired_'+Path(rel).stem+'.png'))
print('C2 display formatting and 6.12 headings repaired; no numeric values changed.')
