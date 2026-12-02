"""Relabel the continued D3 vector panels, preserving every plotted path."""
from pathlib import Path
import pymupdf as pdf
CHAPTER=Path(__file__).resolve().parents[2]
src=Path(__file__).resolve().parent/'source_art/AIR_stimulus_mechanics.pdf'
doc=pdf.open(src);pg=doc[0]
spans=[s for b in pg.get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans'] if s['text'] in ['(A)','(B)','(C)']]
assert len(spans)==3
for s in spans: pg.add_redact_annot(s['bbox'],fill=(1,1,1))
pg.apply_redactions(images=0,graphics=0,text=0)
for s,new in zip(spans,['(E)','(F)','(G)']):
    pg.insert_text(s['origin'],new,fontsize=s['size'],fontname='ArialBold',fontfile=r'C:\Windows\Fonts\arialbd.ttf')
doc.subset_fonts();doc.save(CHAPTER/'AIR_stimulus_mechanics.pdf',garbage=4,deflate=True)
doc.close()
alt=CHAPTER/'AIR_stimulus_mechanics.alt.txt'
text=alt.read_text(encoding='utf-8')
prefix='Continuation of Figure D3. Panels (E), (F), and (G) show right hip, knee, and ankle coordinates, respectively. '
if not text.startswith(prefix):alt.write_text(prefix+text,encoding='utf-8')
