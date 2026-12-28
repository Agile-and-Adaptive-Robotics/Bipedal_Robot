"""Compose a four-panel engineering figure for the knee dynamometer discussion.
Keep the seated reference illustration unaltered. The proposed rig, free-body
diagram, measurement flow, text, axes, and plot are original vector artwork.
Run with Python + ReportLab. The human data are in human_extension.csv.
"""
from pathlib import Path
from math import pi,cos,sin,radians,hypot
import csv,sys,os
sys.path.append('D:/Anaconda/Lib/site-packages')
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
w=Path(__file__).resolve().parent
font_dir=Path(os.environ.get('WINDIR',r'C:\Windows'))/'Fonts'
for face,file in [('reg','arial'),('bd','arialbd'),('it','ariali')]:
    pdfmetrics.registerFont(TTFont(face,str(font_dir/(file+'.ttf'))))
W,H=460,352
c=canvas.Canvas(str(w/'knee_dynamometer.pdf'),pagesize=(W,H),pageCompression=1,invariant=1,initialFontName='reg')
c.setTitle("Measuring knee power during extension")
c.setAuthor('Bolen dissertation • Chapter 7')
ink='#142F41'; steel='#436071'; muted='#587486'; pale='#EAF2F7';rule='#B4C7D1'
teal='#006460'; skin='#D7EFEB';blue='#00678A';maroon='#A83B10';pink='#F6C3AE'
white='#FFFFFF';dark='#143746';orange='#BB481A'
def stroke(col,width=1,dash=()):
    c.setStrokeColor(HexColor(col));c.setLineWidth(width);c.setLineJoin(1);c.setLineCap(1)
    c.setDash(dash)
def line(pts,col=ink,width=1,dash=()):
    stroke(col,width,dash)
    p=c.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
    for x,y in pts[1:]:p.lineTo(x,H-y)
    c.drawPath(p)
def poly(pts,fill=ink,edge=ink,th=.8):
    stroke(edge,th);c.setFillColor(HexColor(fill));p=c.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
    for x,y in pts[1:]: p.lineTo(x,H-y)
    p.close();c.drawPath(p,stroke=1,fill=1)
def rect(x,y,b,h,fill=white,edge=steel,th=.8,rad=0):
    stroke(edge,th);c.setFillColor(HexColor(fill))
    c.roundRect(x,H-y-h,b,h,rad,stroke=int(th>0),fill=1)
def circ(x,y,r,fill=white,edge=ink,th=1):
    stroke(edge,th);c.setFillColor(HexColor(fill));c.circle(x,H-y,r,stroke=int(bool(th)),fill=1)
def label(x,y,s,align='left',font='reg',size=10.5,col=ink,angle=0):
    c.saveState();c.translate(x,H-y);c.rotate(angle)
    c.setFillColor(HexColor(col));c.setFont(font,size)
    method={'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align]
    method(0,-size*.335,s);c.restoreState()
def tip(a,b,col=ink,l=5,wide=4):
    dx=b[0]-a[0];dy=b[1]-a[1];s=hypot(dx,dy);dx/=s;dy/=s
    x,y=b[0]-dx*l,b[1]-dy*l
    poly([b,(x-dy*wide/2,y+dx*wide/2),(x+dy*wide/2,y-dx*wide/2)],col,col,.4)
def arrow(pts,col=ink,width=1,end=5,wide=4):
    line(pts,col,width);tip(pts[-2],pts[-1],col,end,wide)
def leader(pts,col=steel):
    line(pts,white,2.2);line(pts,col,.82)
    circ(*pts[-1],1.8,col,white,.5)
def head(x,y,s):
    label(x,y,s,'left','bd',11.8)
def segment(p,q,th,fill=pale,edge=steel):
    line([p,q],edge,th+1.8);line([p,q],fill,th)
def bpa(x,y,L):
    # Two connectors, a braided central section, and the tendon exit.
    pts=[(x,y-dy) for dy in [3.2]]+[(x+5,y-5),(x+12,y-6),(x+L-12,y-6),(x+L-5,y-5),(x+L,y-3.2),
       (x+L,y+3.2),(x+L-5,y+5),(x+L-12,y+6),(x+12,y+6),(x+5,y+5),(x,y+3.2)]
    poly(pts,pink,ink,.82)
    for z in range(4,L-9,6):
        t=4.8 if z<9 or z>L-15 else 5.65
        for sign in [-1,1]:line([(x+z,y-sign*t),(x+z+6,y+sign*t)],'#833819',.53)
    rect(x-2,y-4,4.3,8,muted,ink,.6);rect(x+L-2.3,y-4,4.3,8,muted,ink,.6)
def bearing(x,y):
    circ(x,y,8.8,white,ink,1);circ(x,y,4.5,pale,steel,.8);circ(x,y,1.55,ink,ink,.3)
    line([(x-11,y),(x+11,y)],ink,.55);line([(x,y-11),(x,y+11)],ink,.55)
# A. The unmodified seated-human reference schematic. External vector leaders.
head(1,9,'(A)   Human knee dynamometer')
c.drawImage(str(w/'seated_reference.png'),-8,H-172,225,150,preserveAspectRatio=True)
label(109,36,'Drive motor','left','reg',10.5)
leader([(132,43),(132,56),(116,85)])
label(155,69,'Encoder')
leader([(151,69),(143,69),(114,99)])
label(166,101,'Lever arm')
leader([(162,101),(150,101),(131,111)])
label(219,157,'Shank cuff','right')
leader([(168,153),(161,153),(145,126)])
# B. Instantaneous representation, as seen from lateral side.
head(238,9,'(B)   Proposed robot test')
# Robot fixture and beam.
rect(244,49,7,79,'#C8D5DE',ink,.8)
for t in range(52,126,6):line([(244,t),(238,t+5)],muted,.72)
rect(252,85,101,16,pale,steel,1)
line([(253,93),(336,93)],rule,.65,(5,3))
label(289,93,'Fixed thigh','center','bd',10.2)
segment((350,93),(434.5,158.4),13,pale)
segment((350,93),(415.2,143.4),4.8,'#BED3DE',steel)
# Distal cuff, allowing relative travel at the machine contact.
u=(.791,.612);v=(-u[1],u[0]);cp=(413.5,142)
def local(s,t):return cp[0]+s*u[0]+t*v[0],cp[1]+s*u[1]+t*v[1]
poly([local(-4.8,-11),local(4.8,-11),local(4.8,11),local(-4.8,11)],steel,ink,.8)
circ(*cp,2.6,white,ink,.8)
# Attachment segments. The schematic makes no claim about exact routing or cam geometry.
for y in [61,123]:
    line([(251,y),(264,y)],ink,1.25);bpa(261,y,55)
line([(316,61),(350,61),(361,66),(368,74),(380,108)],ink,1.15)
circ(380,108,2.4,white,ink,1.1)
line([(316,123),(360,123),(372,118)],ink,1.15)
circ(372,118,2.4,white,ink,1.1)
bearing(350,93)
label(254,39,'Extensor BPA')
label(254,139,'Flexor BPA')
# Reaction torque due to the externally applied cuff force. Positive extension is CCW.
arc=[(350+36*cos(radians(t)),93+36*sin(radians(t))) for t in range(-79,1,2)]
arrow(arc,maroon,1.8,7.1,6.1)
label(399,39,'Reaction torque','center','bd',10.3,maroon)
line([(401,47),(401,55),(382,75)],maroon,.82)
xR,yR=local(0,38)
arrow([local(0,2.5),(xR,yR)],maroon,1.9,7.5,6.2)
label(383,169,'Reaction force','right','bd',10.3,maroon)
# Rotational center identified separately from the fixed motor pivot.
label(402,108,'Knee axis','left','reg',10.5)
leader([(398,108),(390,108),(384,101),(350,93)])
# C. Torque calibration and angular velocity share the time base.
head(1,196,'(C)   Computing knee power')
def block(x,y,b,h,lines,fill=pale,edge=steel):
    rect(x,y,b,h,fill,edge,.84,2)
    for i,t in enumerate(lines):
        label(x+b/2,y+h/2+(i-(len(lines)-1)/2)*12,t,'center','reg',10.25)
block(1,219,78,23,['Encoder'])
block(1,258,78,23,['Torque sensor'])
block(1,290,78,23,['Load cell'])
block(1,322,78,23,['Motor current'])
block(111,214,102,33,['Angular velocity','ω = dθ/dt'],skin,teal)
block(111,275,102,33,['Calibrated knee','torque τ'],skin,teal)
arrow([(79,230.5),(111,230.5)])
arrow([(79,269.5),(95,269.5),(95,283),(111,283)])
arrow([(79,301.5),(89,301.5),(89,291.5),(111,291.5)])
arrow([(79,333.5),(95,333.5),(95,300),(111,300)])
# The load cell and motor current provide independent torque estimates for calibration.
rect(111,322,102,23,ink,ink,.75,2)
label(162,333.5,'P = τ ω','center','bd',12,white)
arrow([(162,308),(162,322)],teal)
arrow([(213,230.5),(224,230.5),(224,333.5),(213,333.5)],teal)
# D. Original plot from digitized human data, angle convention retained.
head(238,196,'(D)   Human knee extension')
with (w/'human_extension.csv').open(encoding='utf8') as f:
    data=[tuple(map(float,row)) for row in list(csv.reader(f))[1:]]
x0,x1,y0,y1=280,451,316,222
X=lambda x:x0+(x-44)*(x1-x0)/(132-44)
Y=lambda y:y0-(y-0)*(y0-y1)/50
for val in [0,10,20,30,40,50]:
    yy=Y(val)
    line([(x0,yy),(x1,yy)],rule,.58)
    label(x0-6,yy,str(val),'right',size=10.2)
line([(x0,y1),(x0,y0),(x1,y0)],ink,.88)
for val in [50,70,90,110,130]:
    line([(X(val),y0),(X(val),y0+3)],ink,.8)
    label(X(val),y0+11,str(val),'center',size=10.2)
label(247,269,'Power (W)','center','reg',10.5,ink,90)
label((x0+x1)/2,344,'Extension angle (°)','center','reg',10.5)
line([(x0,Y(22)),(x1,Y(22))],steel,1.1,(5,3))
label(x0+3,Y(22)-8,'Mean 22 W','left','reg',10.3,steel)
line([(X(x),Y(y)) for x,y in data],blue,1.85)
peak=max(data,key=lambda p:p[1])
circ(X(peak[0]),Y(peak[1]),2.8,blue,white,.7)
label(X(108),211,'Peak 47 W','center','bd',10.3,blue)
line([(X(108),217),(X(108),Y(peak[1])-3)],blue,.78)
c.showPage();c.save()
