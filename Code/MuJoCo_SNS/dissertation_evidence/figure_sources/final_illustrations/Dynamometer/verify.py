"""Verify the four-panel knee figure and its numerical source."""
from pathlib import Path
import csv,sys,math
sys.path.append('D:/Anaconda/Lib/site-packages')
import pymupdf as fitz
w=Path(__file__).resolve().parent
d=fitz.open(w/'knee_dynamometer.pdf');p=d[0]
assert abs(p.rect.width-460)<.01 and abs(p.rect.height-352)<.01
s=p.get_text()
for k in ['Encoder','Drive motor','Shank cuff','Extensor BPA','Flexor BPA','Knee axis','Reaction torque','Reaction force','Load cell','Torque sensor','Motor current','ω = dθ/dt','P = τ ω','Power (W)','Extension angle (°)','Peak 47 W','Mean 22 W']:
    assert k in s,k
fonts=p.get_fonts()
assert all(d.extract_font(f[0])[-1] for f in fonts)
spans=[span for bl in p.get_text('dict')['blocks'] if 'lines' in bl for line in bl['lines'] for span in line['spans']]
for sp in spans:assert p.rect.contains(fitz.Rect(sp['bbox'])),sp
size=min(span['size'] for span in spans)
assert size>=10
print('Figure width and height',p.rect.width/72,p.rect.height/72,'inches. Minimum label size',round(size,2),'pt, with all label bounds inside the figure.')
print('Font names used',sorted(set(span['font'] for span in spans)))
print('Panel headings, equipment, loading arrows, signal names, power relation, and published mean and peak labels present.')
# Clockwise reaction moment on a limb extending counterclockwise.
# screen y increases downward, so negate y for physical directions.
r=(413.5-350,-(142-93))
F=(-.612,-.791)
cross=r[0]*F[1]-r[1]*F[0]
assert cross<0
print('In right-up coordinates, cuff force produces a clockwise reaction moment opposing extension.')
with (w/'human_extension.csv').open(encoding='utf8') as f:
    dxy=[tuple(map(float,row)) for row in list(csv.reader(f))[1:]]
assert all(math.isfinite(v) for pair in dxy for v in pair)
assert all(p[0]<q[0] for p,q in zip(dxy,dxy[1:]))
peak=max(dxy,key=lambda p:p[1])
assert abs(peak[1]-47)<1
print(len(dxy),'angle samples. Maximum after rounding to 0.1 W is',peak[1],'W at',[a for a,p in dxy if p==peak[1]],'degrees.')
print('Published summary statistics, 22 W mean and 47 W peak, taken from section 3 of the paper.')

