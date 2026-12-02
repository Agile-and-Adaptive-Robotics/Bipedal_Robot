"""Normalize panel markers using archived vector art; preserve the plotted paths."""
from pathlib import Path
import re,shutil,json
import pymupdf as pdf
D=Path(__file__).resolve().parents[2];F=D/'Figures'
BOLD=r'C:\Windows\Fonts\arialbd.ttf';REG=r'C:\Windows\Fonts\arial.ttf'
records=[]
specs=[('15-background/masters_torque_comparison.pdf','legacy'),('30-torque/testJigs_reviewed.pdf','jigs'),('30-torque/bktFrame.pdf','bracket'),('30-torque/pinned_extensor_torque.pdf','trials'),('60-sns/controller_retest_and_optimization.pdf','title'),('60-sns/w2l_feedback_short.pdf','feedback'),('70-overall/bpa_construction.pdf','title'),('70-overall/bpa_loading_conditions.pdf','title'),('95-AppendixD/CAD_supported_traces.pdf','bare')]
for rel,kind in specs:
    dst=F/rel;old=dst.parent/'Components/revision_sources'/dst.name;old.parent.mkdir(parents=True,exist_ok=True)
    if not old.exists():shutil.copy2(dst,old)
    doc=pdf.open(old);pg=doc[0];changes=[]
    spans=[s for b in pg.get_text('dict')['blocks'] if'lines'in b for l in b['lines']for s in l['spans']]
    for s in spans:
        raw=s['text'];t=raw.strip();rect=pdf.Rect(s['bbox']);x,y=s['origin'];size=s['size'];new=None;bold=True
        if kind=='legacy'and re.fullmatch(r'[A-F]\)',t):
            letter=t[0];i=ord(letter)-65;x=3 if i%2==0 else 204;y=[13,156,307][i//2];new='('+letter+')';size=12
        elif kind=='jigs'and re.fullmatch(r'[A-C]\)',t):new='('+t[0]+')';size=14
        elif kind=='bracket'and re.fullmatch(r'\([A-D]\)',t):new=t;size=24
        elif kind=='trials'and t in ['Training','Validation']:
            new=t+' trials';size=11.3;face=pdf.Font(fontfile=BOLD);x=rect.x0+rect.width/2-face.text_length(new,fontsize=size)/2
        elif kind=='title'and re.match(r'^[AB]\s+',t):new='('+t[0]+') '+t[1:].lstrip()
        elif kind=='feedback'and t=='Feedback disabled':new='Combined sensory removal';size=12.5;bold=False;x=300
        elif kind=='bare'and t in ['A','B','C','D']:new='('+t+')';size=10.8;x=3
        if new is not None:
            pg.add_redact_annot(rect,fill=(1,1,1));changes.append(dict(before=raw,after=new,origin=(x,y),size=size,bold=bold))
    if not changes:raise AssertionError((rel,'no marker candidates'))
    pg.apply_redactions(images=0,graphics=0,text=0)
    for c in changes:pg.insert_text(c['origin'],c['after'],fontsize=c['size'],fontname='ArialBold'if c['bold']else'Arial',fontfile=BOLD if c['bold']else REG)
    doc.subset_fonts();doc.save(dst,garbage=4,deflate=True);doc.close()
    alt=dst.with_suffix('.alt.txt');prior=old.with_suffix('.alt.txt')
    if alt.exists()and not prior.exists():shutil.copy2(alt,prior)
    if prior.exists():
        txt=prior.read_text(encoding='utf-8')
        if kind=='feedback'and 'combined sensory-removal condition'not in txt:txt+=' The right column is the combined sensory-removal condition, rather than an unspecified feedback deletion.'
        if kind=='legacy'and 'Bold uppercase panel markers'not in txt:txt+=' Bold uppercase panel markers are at the upper left of each of the six views.'
        if kind=='trials':txt=re.sub(r'\b(Training|Validation)\b(?! trials)',r'\1 trials',txt)
        alt.write_text(txt.strip()+'\n',encoding='utf-8')
    records.append(dict(file=rel,changes=changes))
(D/'Notes/revision_20261122/figure_label_changes.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
print('Normalized markers in',len(records),'figures')
