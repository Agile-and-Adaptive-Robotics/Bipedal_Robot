from pathlib import Path
import pymupdf as fitz,re,json,hashlib
HERE=Path(__file__).resolve().parent
R=HERE.parents[2]
manifest={}
# Remove all surrounding article content, retaining the exact embedded circuit image.
for stem in ['dirusso_spinal_network','shevtsova_spinal_circuit']:
 src=HERE/(stem+'_before.pdf');d=fitz.open(src);p=d[0];images=p.get_images();assert len(images)==1
 xref=images[0][0];rect=p.get_image_rects(xref)[0];before=hashlib.sha256(d.xref_stream_raw(xref)).hexdigest()
 ref=d.get_new_xref();d.update_object(ref,'<<>>');stream=f'q\n{rect.width:.9f} 0 0 {rect.height:.9f} {rect.x0:.9f} {p.rect.height-rect.y1:.9f} cm\n/Circuit Do\nQ\n'
 d.update_stream(ref,stream.encode('ascii'));p.set_contents(ref);d.xref_set_key(p.xref,'Resources',f'<< /XObject << /Circuit {xref} 0 R >> >>')
 target=R/(stem+'.pdf');d.save(target,garbage=4,deflate=True);d.close();check=fitz.open(target);assert len(check[0].get_images())==1
 after=hashlib.sha256(check.xref_stream_raw(check[0].get_images()[0][0])).hexdigest();assert before==after
 assert check[0].get_text().strip()=='';assert not check[0].get_xobjects()
 manifest[stem]={'exact_compressed_image_preserved':True,'image_sha256':after,'surrounding_article_content_removed':True,'placement':list(rect)}
# Enlarge arrowhead triangles while retaining the vector drawing and all other operators.
src=HERE/'actuator_technology_comparison_before.pdf';d=fitz.open(src);p=d[0];count=0
num=rb'(-?(?:\d+(?:\.\d*)?|\.\d+))';pattern=re.compile(num+rb' '+num+rb' m\s*'+num+rb' '+num+rb' l\s*'+num+rb' '+num+rb' l\s*h\s*f\b')
def enlarge(m):
 global count
 a=list(map(float,m.groups()));tip=a[2:4];scale=1.75
 pts=[(tip[0]+scale*(a[0]-tip[0]),tip[1]+scale*(a[1]-tip[1])),tuple(tip),(tip[0]+scale*(a[4]-tip[0]),tip[1]+scale*(a[5]-tip[1]))];count+=1
 return ('\n'.join(f'{x:.8g} {y:.8g} '+op for (x,y),op in zip(pts,['m','l','l']))+'\nh\nf').encode('ascii')
for xref in p.get_contents():
 stream=d.xref_stream(xref);updated=pattern.sub(enlarge,stream);d.update_stream(xref,updated)
assert count==30,count
text=p.get_text();target=R/'actuator_technology_comparison.pdf';d.save(target,garbage=4,deflate=True);d.close();assert fitz.open(target)[0].get_text()==text
manifest['actuator_technology_comparison']={'arrowhead_linear_scale':1.75,'arrowhead_path_occurrences':count,'unique_arrowheads':15,'tips_fixed':True,'other_vector_operators_unchanged':True,'text_unchanged':True}
(HERE/'regeneration_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print(json.dumps(manifest,indent=2))

# Replace the four raster-embedded panel titles with readable vector titles.
src=HERE/'masters_torque_comparison_before.pdf';d=fitz.open(src);p=d[0];fontfile=r'C:\Windows\Fonts\arialbd.ttf';font=fitz.Font(fontfile=fontfile);titles=[]
for panel,x,y,title in [('C',0,145,'Knee Torque, bifemlh, Z axis'),('D',201,145,'Knee Torque, bifemlh, Z axis'),('E',0,296,'Hip Torque, bifemlh, Z axis'),('F',201,296,'Hip Torque, bifemlh, Z axis')]:
 if panel=='E':p.draw_rect(fitz.Rect(63,307,132,315),color=None,fill=(1,1,1),overlay=True)
 rect=fitz.Rect(x+24,y-1,x+200,y+15);p.draw_rect(rect,color=None,fill=(1,1,1),overlay=True);size=10;origin=(x+100-font.text_length(title,fontsize=size)/2,y+10.5);p.insert_text(origin,title,fontsize=size,fontname='ArialPanelTitle',fontfile=fontfile,color=(0,0,0));titles.append({'panel':panel,'title':title,'asset_font_pt':size,'white_title_region':list(rect)})
d.subset_fonts();d.save(R/'masters_torque_comparison.pdf',garbage=4,deflate=True);d.close();manifest['masters_torque_comparison']={'panel_titles':titles,'original_plot_images_unchanged':True,'panel_markers_retained':True};(HERE/'regeneration_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
