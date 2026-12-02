"""Recompose the verified native images and the bridge signal path for print.

The source plates are preserved in Deprecated/revision_20261122. No simulation
or renderer is run. The two embedded model images are copied without alteration.
The circuit is a labeled vector transcription of test_robot_bridge.m:37-55.
"""
from pathlib import Path
import math
import pymupdf as pdf

CHAPTER=Path(__file__).resolve().parents[2]
OLD=Path(__file__).resolve().parent/'source_plates'
FONT=Path(r'C:\Windows\Fonts\arial.ttf')
BOLD=Path(r'C:\Windows\Fonts\arialbd.ttf')
INK=(.10,.15,.18)

def text(pg,x,y,s,size=12,bold=False):
    for i,line in enumerate(s.split('\n')):
        pg.insert_text((x,y+size*1.17*i),line,fontsize=size,
            fontname='ArialBold' if bold else 'Arial',fontfile=str(BOLD if bold else FONT),color=INK)

def model(pg,source,index,rect):
    image=source[0].get_images()[index]
    stream=source.extract_image(image[0])['image']
    mask=source.extract_image(image[1])['image'] if image[1] else None
    pg.insert_image(rect,stream=stream,mask=mask,keep_proportion=True)

def arrow(pg,points):
    pg.draw_polyline(points,color=INK,width=1.3)
    a,b=points[-2:];dx=b[0]-a[0];dy=b[1]-a[1];m=math.hypot(dx,dy)
    ux,uy=dx/m,dy/m
    pg.draw_polyline([b,(b[0]-5*ux-2.5*uy,b[1]-5*uy+2.5*ux),
                        (b[0]-5*ux+2.5*uy,b[1]-5*uy-2.5*ux),b],color=INK,fill=INK,closePath=True)

def box(pg,rect,label,size=12):
    pg.draw_rect(rect,color=INK,width=1.1,fill=(.97,.98,.99))
    lines=label.split('\n');font=pdf.Font(fontfile=str(FONT))
    y=rect.y0+(rect.height-len(lines)*size*1.17)/2+size
    for line in lines:
        text(pg,rect.x0+(rect.width-font.text_length(line,fontsize=size))/2,y,line,size)
        y+=size*1.17

def save(doc,name):
    doc.subset_fonts();doc.save(CHAPTER/name,garbage=4,deflate=True);doc.close()

def main():
    with pdf.open(OLD/'gait2392_human_models.pdf') as src:
        doc=pdf.open();pg=doc.new_page(width=468,height=310)
        text(pg,62,17,'(A)',14,True);text(pg,278,17,'(B)',14,True)
        model(pg,src,0,pdf.Rect(56,25,199,305))
        model(pg,src,1,pdf.Rect(272,25,415,305))
        save(doc,'gait2392_human_models.pdf')
    with pdf.open(OLD/'gait2392_robot_models.pdf') as src:
        doc=pdf.open();pg=doc.new_page(width=468,height=456)
        text(pg,62,17,'(A)',14,True);text(pg,278,17,'(B)',14,True)
        model(pg,src,0,pdf.Rect(56,24,199,269))
        model(pg,src,1,pdf.Rect(272,24,415,269))
        text(pg,5,291,'(C)',14,True)
        box(pg,pdf.Rect(5,334,65,376),'Constant\n0 / 2 nA')
        box(pg,pdf.Rect(89,334,202,376),'Nonspiking\nmotor neuron')
        box(pg,pdf.Rect(232,334,324,376),'Gain\n92-channel map')
        box(pg,pdf.Rect(353,334,463,376),'MuJoCo\nmechanics')
        arrow(pg,[(65,355),(89,355)])
        arrow(pg,[(202,355),(232,355)])
        text(pg,206,349,'2',10)
        arrow(pg,[(324,355),(353,355)])
        text(pg,328,348,'u',11)
        box(pg,pdf.Rect(172,298,277,320),'Terminator',11.5)
        arrow(pg,[(202,342),(216,342),(216,320)])
        text(pg,224,332,'1: voltage',12)
        box(pg,pdf.Rect(245,414,358,449),'Bus Selector\nroute_force',11.5)
        box(pg,pdf.Rect(93,414,211,449),'Out1: Force (N)',12)
        arrow(pg,[(408,376),(408,431),(358,431)])
        text(pg,371,403,'sensor bus',11)
        arrow(pg,[(245,431),(211,431)])
        text(pg,5,396,'Command map: right vastus medialis only (channel 29).',12)
        save(doc,'gait2392_robot_models.pdf')
    (CHAPTER/'gait2392_human_models.alt.txt').write_text('Two enlarged anterior oblique model views. (A) The OpenSim Gait2392 human model at its initial pose. (B) The native MuJoCo rendering of its conversion at the saved default pose. Both original model images are preserved. These orientation views do not show the repaired patellar route in detail.\n',encoding='utf-8')
    (CHAPTER/'gait2392_robot_models.alt.txt').write_text('(A) OpenSim source with 25 modified right-side routes and original human routes on the left. (B) Native MuJoCo rendering of the bilateral mirrored conversion 25 ms into a right vastus medialis activation trial. The preparation re-enabled 19 disabled right-side muscles. (C) Constant current 0 or 2 nA enters a nonspiking motor neuron. Voltage output 1 terminates; motor output 2 passes through a 92-channel gain map to MuJoCo u. Only right vastus medialis, channel 29, is commanded. The sensor bus returns route_force through a Bus Selector to Out1 Force in newtons. No sensory return closes a reflex loop.\n',encoding='utf-8')

if __name__=='__main__': main()
