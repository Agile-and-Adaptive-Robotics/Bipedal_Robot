"""Draw the recorded measurements and saved design/reference arrays, unchanged.

Run using the bundled Python with reportlab. The retained source JSON/CSV keeps
the removed pressure-specific predictions for provenance. No model is rerun.
"""
from pathlib import Path
import json,math
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

HERE=Path(__file__).resolve().parent
CHAPTER=HERE.parents[1]
PAGE=(422,338);LEFT,RIGHT,BOTTOM,TOP=46.5,418.5,39.125,332.375
XLIM=(-125,15);BLUE=(0,0,1);MAGENTA=(.804,.204,.710);BLACK=(0,0,0);LOW=(157/255,2/255,215/255)
for name,file in [('ArialBold','arialbd.ttf'),('ArialBoldItalic','arialbi.ttf')]:pdfmetrics.registerFont(TTFont(name,Path(r'C:\Windows\Fonts')/file))
def scale(v,lim,a,b):return a+(v-lim[0])*(b-a)/(lim[1]-lim[0])
def curve(c,pts,role):
    c.saveState();c.setStrokeColorRGB(*(BLACK if role=='human' else MAGENTA));c.setLineWidth(3 if role=='human' else 2.5)
    if role=='human':c.setDash([3,3])
    p=c.beginPath();p.moveTo(*pts[0])
    for pt in pts[1:]:p.lineTo(*pt)
    c.drawPath(p,stroke=1,fill=0);c.restoreState()
def dot(c,x,y,area,alpha=.75,low=False):
    c.saveState();c.setFillColorRGB(*(LOW if low else BLUE));c.setFillAlpha(alpha)
    if low:
        r=math.sqrt(math.pi*area/8);p=c.beginPath();p.moveTo(x,y+r);p.lineTo(x+r,y);p.lineTo(x,y-r);p.lineTo(x-r,y);p.close();c.drawPath(p,fill=1,stroke=0)
    else:c.circle(x,y,math.sqrt(area)/2,fill=1,stroke=0)
    c.restoreState()
def draw(kind):
    source=json.loads((HERE/(kind+'_data.json')).read_text(encoding='utf-8'));data={s['name']:s for s in source['series']};ylim=source['ylim']
    c=canvas.Canvas(str(CHAPTER/(kind+'_validation.pdf')),pagesize=PAGE,invariant=1,initialFontName='ArialBold',initialFontSize=12)
    c.setTitle('Measured '+kind+' torque and 620 kPa design prediction')
    x=lambda v:scale(v,XLIM,LEFT,RIGHT);y=lambda v:scale(v,ylim,BOTTOM,TOP)
    c.setStrokeColorRGB(.1294,.1294,.1294);c.setFillColorRGB(.1294,.1294,.1294);c.setLineWidth(2)
    c.line(LEFT,BOTTOM,RIGHT,BOTTOM);c.line(LEFT,BOTTOM,LEFT,TOP)
    for v in range(-125,16,5):
        major=v%30==0;c.line(x(v),BOTTOM,x(v),BOTTOM+(9.3 if major else 4.65))
        if major:c.drawCentredString(x(v),BOTTOM-15.65,str(v))
    for v in range(int(ylim[0])+int(ylim[0])%2,int(ylim[1])+1,2):
        major=v%10==0;c.line(LEFT,y(v),LEFT+(9.3 if major else 4.65),y(v))
        if major:c.drawRightString(LEFT-4.5,y(v)-4.12,str(v))
    c.saveState();c.translate(9.5,(TOP+BOTTOM)/2);c.rotate(90);c.setFont('ArialBold',10);c.drawCentredString(0,0,'Torque, N m');c.restoreState()
    cx=(LEFT+RIGHT)/2;c.setFont('ArialBoldItalic',12.75);c.drawString(cx-13.8,8,'θ');c.setFont('ArialBold',10.5);c.drawString(cx-5.9,2.5,'k');c.setFont('ArialBold',12.75);c.drawString(cx+1,8,', °')
    for role in ['design','human']:
        s=data[role];assert len(s['x'])==len(s['y'])==100;curve(c,[(x(a),y(t)) for a,t in zip(s['x'],s['y'])],role)
    s=data['measured'];assert len(s['x'])==(9 if kind=='extensor' else 15)
    for i,(a,t) in enumerate(zip(s['x'],s['y'])):dot(c,x(a),y(t),s['area'][i] if isinstance(s['area'],list) else s['area'],s['alpha'],source['pressure_kPa'][i]<600)
    labels=[('design','Predicted, 620 kPa'),('human','Vastus medialis target' if kind=='extensor' else 'Biceps femoris short-head target'),('measured','Measured')]
    if all(p<600 for p in source['pressure_kPa']):labels=labels[:2]
    labels.append(('low','Measured, below 600 kPa'))
    width=194.25;height=37.215 if len(labels)==3 else 48.75;x0=RIGHT-width-8 if kind=='extensor' else 64.5;y0=TOP-height-8 if kind=='extensor' else 55.375
    c.setFillColorRGB(1,1,1);c.setStrokeColorRGB(.1294,.1294,.1294);c.setLineWidth(2);c.rect(x0,y0,width,height,fill=1,stroke=1)
    c.setFillColorRGB(0,0,0);c.setFont('ArialBold',9.75)
    for i,(role,label) in enumerate(labels):
        base=y0+height-10.45-i*11.535;cy=base+3.38
        if role in ['measured','low']:dot(c,x0+18,cy,36,low=role=='low')
        else:curve(c,[(x0+3,cy),(x0+33,cy)],role)
        c.drawString(x0+35.25,base,label)
    c.showPage();c.save()
    alt=('Nine positive extension-torque measurements with marker area proportional to recorded pressure, 256–488 kPa. All exceed the vastus medialis reference. ' if kind=='extensor' else 'Fifteen negative flexion-torque measurements with constant marker area and 75 percent opacity. All exceed the biceps femoris short-head reference in magnitude at their recorded pressures, 226.5–638 kPa. Five exceed 620 kPa, including the smallest-margin point. ')
    (CHAPTER/(kind+'_validation.alt.txt')).write_text(alt+'A magenta curve is the saved 100-point design prediction at 620 kPa. A black dashed curve is the saved 100-point human reference. Blue circles identify measurements at or above 600 kPa; magenta-2 diamonds identify measurements below 600 kPa. Only categories present in the data appear in the legend. Pressure-specific prediction markers are omitted.\n',encoding='utf-8')
if __name__=='__main__':
    draw('extensor');draw('flexor')
