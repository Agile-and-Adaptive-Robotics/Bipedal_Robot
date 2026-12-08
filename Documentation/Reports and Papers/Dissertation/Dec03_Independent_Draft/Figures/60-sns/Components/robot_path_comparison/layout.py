from pathlib import Path
import io,shutil,pymupdf as fitz
from PIL import Image
t=Path(__file__).parent
out=Path(r'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\Figures\60-sns')
d=fitz.open();page=d.new_page(width=468,height=420)
for label,x in [('A',45),('B',280)]:page.insert_text((x,18),'('+label+')',fontname='ArialBold',fontfile=r'C:\Windows\Fonts\arialbd.ttf',fontsize=14)
for name,box in [('opensim_robot_27.png',fitz.Rect(10,27,229,415)),('mujoco_robot_27.png',fitz.Rect(242,27,461,415))]:
 img=Image.open(t/name)
 if img.mode=='RGBA':img=img.crop(img.getchannel('A').getbbox())
 else:img=img.crop((270,45,750,1450))
 b=io.BytesIO();img.save(b,format='PNG')
 page.insert_image(box,stream=b.getvalue(),keep_proportion=True)
target=out/'gait2392_robot_models.pdf'
d.subset_fonts();d.save(target,deflate=True,garbage=4);d.close()
components=out/'Components'/'robot_path_comparison';components.mkdir(parents=True,exist_ok=True)
for n in ['render_paths.py','layout.py','rendered_paths.json']:shutil.copy2(t/n,components/n)
with fitz.open(target)as p:p[0].get_pixmap(matrix=fitz.Matrix(1.5,1.5),alpha=False).save(t/'robot_comparison_proof.png')
print(target)
