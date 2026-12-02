"""Keep pinned-flexor vector plots and enlarge labels, with one shared key."""
from pathlib import Path
import re,math
import pymupdf as pdf
CHAPTER=Path(__file__).resolve().parents[2]
FONT=r'C:\Windows\Fonts\arialbd.ttf'
face=pdf.Font(fontfile=FONT)
def text(pg,x,y,s,size=16):pg.insert_text((x,y),s,fontsize=size,fontname='ArialBold',fontfile=FONT)
for name in ['FlxPin_preopt_publication','FlxPin_optimized_publication']:
    src=pdf.open(Path(__file__).resolve().parent/'source_art'/(name+'.pdf'));pg=src[0]
    spans=[(s,l['dir']) for b in pg.get_text('dict')['blocks'] if'lines'in b for l in b['lines'] for s in l['spans']]
    small=[]
    for s,direction in spans:
        label=s['text'].strip()
        # Axis numerals, resting lengths, trial tags, and panel letters.
        if re.fullmatch(r'-?\d+(?:\.\d+)?',label) or 'cm'in label or label in ['Training','Validation','(A)','(B)','(C)','(D)','Torque, N m']:
            pg.add_redact_annot(s['bbox'],fill=(1,1,1));small.append((s,direction))
        elif label in ['Hybrid','Measured','Hunt equation','Unoptimized','Optimized']:
            pg.add_redact_annot(s['bbox'],fill=(1,1,1))
    pg.apply_redactions(images=0,graphics=0,text=0)
    # Former key sat in the empty lower-left corner of panel D.
    pg.draw_rect(pdf.Rect(416,409,513,452),color=None,fill=(1,1,1))
    doc=pdf.open();out=doc.new_page(width=640,height=546)
    out.show_pdf_page(pdf.Rect(0,0,640,500),src,0)
    for s,direction in small:
        label=s['text'].strip();rect=pdf.Rect(s['bbox']);x,y=s['origin'];size=16
        if label in ['Training','Validation']:label+=' trials'
        if direction==(0.0,-1.0):
            length=face.text_length(label,fontsize=size)
            out.insert_text((x,rect.y0+rect.height/2+length/2),label,fontsize=size,fontname='ArialBold',fontfile=FONT,rotate=90)
        else:
            width=face.text_length(label,fontsize=size)
            if re.fullmatch(r'-?\d+(?:\.\d+)?',label):
                # Y ticks end at x~82/406; X ticks retain their center.
                x=rect.x1-width if abs(rect.x1-82)<6 or abs(rect.x1-406)<6 else rect.x0+(rect.width-width)/2
            elif 'cm'in label or label in ['Training','Validation']:
                x=rect.x0+(rect.width-width)/2
            if label.startswith('(') and y<15:y=16
            text(out,x,y,label,size)
    entries=[('Hybrid',(1,.843,0),'dot'),('Measured',(0,0,1),'dot'),('Hunt equation',(.4,.4,.4),'dash'),('Unoptimized',(1,.5,.45),'dash')] if 'preopt'in name else [('Measured',(0,0,1),'dot'),('Unoptimized',(1,.5,.45),'dash'),('Optimized',(.804,.204,.710),'line')]
    starts=[28,170,324,496] if len(entries)==4 else [90,270,470]
    for x,(label,color,style) in zip(starts,entries):
        y=526
        if style=='dot':out.draw_circle((x+13,y-5),3.8,color=None,fill=color)
        else:out.draw_line((x,y-5),(x+27,y-5),color=color,width=2.2,dashes='[5 3] 0'if style=='dash'else None)
        text(out,x+33,y,label)
    doc.subset_fonts();doc.save(CHAPTER/(name+'.pdf'),garbage=4,deflate=True);doc.close();src.close()
    alt=CHAPTER/(name+'.alt.txt')
    prior=Path(__file__).resolve().parent/'source_art'/(name+'.alt.txt')
    old=prior.read_text(encoding='utf-8')if prior.exists()else''
    alt.write_text(old.strip()+' The shared legend below the four panels and enlarged numerical labels identify the same original vector series. Panels A and B are training trials; C and D are validation trials. No plotted values changed.\n',encoding='utf-8')
