from pathlib import Path
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Circle,FancyBboxPatch, PathPatch
from matplotlib.path import Path as P
from math import sin,cos,atan2
w=Path(__file__).parent
# Run the published-schematic connectivity assertions against the two archived source tables.
exec((w/'schematic.py').read_text().split('W,H=')[0])
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'font.size':10.4})
ink='#153142';blue='#135578';red='#a33d20';teal='#007864';RG='#f8d488';PF='#ffedb9';MN='#a8dced';IN='#d9eaf5';SN='#d5f0e6';gray='#f1f4f5'
def begin(h):
 global f,a,blocks
 blocks=[]
 f=plt.figure(figsize=(438/72,h/72))
 a=f.add_axes([0,0,1,1]);a.set(xlim=(0,438),ylim=(h,0));a.axis('off')
def text(x,y,s,weight='normal',size=10.3,ha='center',col=ink):
 return a.text(x,y,s,ha=ha,va='center',fontsize=size,weight=weight,color=col,linespacing=1.08)
def title(y,s):
 text(1,y,s,'bold',11.25,'left')
def box(x,y,width,s,c=gray,h=22,b=False):
 a.add_patch(FancyBboxPatch((x-width/2,y-h/2),width,h,boxstyle='round,pad=0,rounding_size=4',ec='#466578',lw=.7,fc=c))
 blocks.append((text(x,y,s,'bold' if b else 'normal'),width,h))
def wire(points,kind='+',color=None):
 x,y=points[-2];u,v=points[-1]
 phi=atan2(v-y,u-x)
 def pt(dx,dy):return u-dx*cos(phi)-dy*sin(phi),v-dx*sin(phi)+dy*cos(phi)
 color=color or {'+':blue,'-':red,'s':ink,'f':teal}[kind]
 a.plot(*zip(*(list(points[:-1])+[pt({'-':3,'+':6.6,'s':5,'f':5}[kind],0)])),color=color,lw=1.03,solid_capstyle='butt')
 if kind=='-':a.add_patch(Circle(pt(3,0),3,fc=color,zorder=4))
 else:
  p=[pt(6.9,0),pt(.45,-3.45),pt(.45,3.45)] if kind=='+' else [pt(0,0),pt(7,-3),pt(7,3)]
  a.add_patch(Polygon(p,ec=color,lw=1.05,fc='white' if kind=='+' else color,zorder=4))
def muscle(x,y):
 a.plot([x-42,x+42],[y,y],lw=2,color='#ac8366')
 for h in [10,5]:
  a.add_patch(PathPatch(P([(x-35,y),(x-21,y-h),(x+21,y-h),(x+35,y),(x+21,y+h),(x-21,y+h),(x-35,y)], [1,4,4,4,4,4,4]),fc='#f2b69d',ec='#a45837',lw=.8,zorder=3))
 a.plot([x-33,x+33],[y,y],color='#a45837',lw=.6,zorder=4)
def save(sub,name,alt):
 f.canvas.draw()
 for t,x,y in blocks:
  r=t.get_window_extent();assert r.width*72/f.dpi<x-3 and r.height*72/f.dpi<y,(t.get_text(),r.width*72/f.dpi,x,y)
 out=w/'src/figs'/sub
 f.savefig(out/(name+'.pdf'));f.savefig(w/(name+'.png'),dpi=155)
 (out/(name+'_alt.txt')).write_text(alt,encoding='utf-8');plt.close(f)
begin(328)
title(9,'(A)   Left knee pathways in W2L')
wire([(220,9),(240,9)]);text(246,9,'Excitatory',ha='left')
wire([(317,9),(337,9)],'s');text(343,9,'Signal',ha='left')
for x,k,s,dir in [(151,39,'Extensor',-1),(287,399,'Flexor',1)]:
 box(x,40,106,s+' PF',PF,b=True)
 box(x,82,106,s+' MN',MN,b=True)
 box(k,82,72,s+' Ib',SN)
 wire([(x,51),(x,71)]);wire([(k-dir*36,82),(x+dir*53,82)])
 wire([(x,93),(x,118)],'s')
 muscle(x,126)
 text(x,144,s+' muscle')
 wire([(x+dir*41,126),(k,126),(k,93)],'f')
 text(k-18*dir,111,'Force',col=teal)
a.plot([2,436],[159,159],lw=.65,color='#b6c5ce')
for y,tit,strings in [(175,'Proposed test after moving an attachment',['Move the attachment\nin CAD','Update the path\nin MuJoCo','Repeat the trial\nthrough Simulink']),(259,'(B)   Staged controller optimization',['Set the target and\nparameter bounds','Simulate and score\neach candidate','Test the best settings\nin a new process'])]:
 title(y,tit)
 for x,s in zip((67,219,371),strings): box(x,y+38,130,s,gray,39)
 for x in [132,284]:wire([(x,y+38),(x+22,y+38)],'s')
a.plot([2,436],[244,244],lw=.65,color='#b6c5ce')
save('60-sns','controller_retest_and_optimization','A. Extensor and flexor pattern formation neurons each excite a motor neuron. Below each motor neuron, the muscle returns force through the corresponding group Ib neuron. The retest would change a CAD attachment, update its path in MuJoCo, and repeat the Simulink trial. B. Set a target and bounds, score simulations, and test the best settings in a fresh process.')
begin(428)
title(9,'(A)   Shared rhythm and motor pathways')
wire([(255,9),(274,9)]);text(280,9,'Excitatory',ha='left')
wire([(350,9),(369,9)],'-');text(374,9,'Inhibitory',ha='left')
box(219,35,80,'Drive')
for x,s,m in [(80,'Extensor','E'),(358,'Flexor','F')]:
 wire([(179 if x==80 else 259,35),(x,35),(x,58)])
 box(x,80,126,s+' RG',RG,44,True)
 box(x,151,126,'PF '+m+'1 and '+m+'2',PF,44,True)
 wire([(x,102),(x,129)])
 wire([(x,173),(x,198)])
for y in (80,151):
 for yy,m,x,v in [(y-12,'E',143,295),(y+12,'F',295,143)]:
  box(219,yy,80,m+' IN',IN,19)
  wire([(x,yy),(179 if x==143 else 259,yy)])
  wire([(259 if x==143 else 179,yy),(v,yy)],'-')
box(219,210,404,'46 motor neurons per side',MN,24,True)
def row(y,L,R,U,k1='+',k2='-',cs=(RG,IN,RG),h=22):
 for x,s,c in zip((66,219,372),(L,R,U),cs):box(x,y,128,s,c,h)
 wire([(130,y),(155,y)],k1);wire([(283,y),(308,y)],k2)
row(246,'Flexor RG','Commissural IN','Opposite flexor RG')
a.plot([2,436],[268,268],lw=.65,color='#b6c5ce')
title(281,'(B)   Selected feedback pathways during the Gait2392 trial')
box(66,308,128,'Psoas Ia and II',SN,28)
box(219,308,128,'Flexor RG and\nPF F1 and F2',PF,28)
wire([(130,308),(155,308)])
box(66,342,128,'Soleus Ib and II',SN,28)
box(219,342,128,'Extensor RG and\nPF E1 and E2',PF,28)
wire([(130,342),(155,342)])
box(372,308,128,'Whole-foot load',gray,21)
box(372,342,128,'Heel and toe inputs',SN,21)
wire([(372,318.5),(372,331.5)],'s');wire([(308,342),(283,342)])
box(66,379,128,'Tibialis anterior Ia',SN,22);box(219,379,128,'Ia inhibitory IN',IN,22);box(372,379,128,'Soleus MN',MN,22)
wire([(130,379),(155,379)]);wire([(283,379),(308,379)],'-')
row(413,'Soleus MN','Renshaw cell','Soleus MN',cs=(MN,IN,MN))
save('97-AppendixF','spike_circuits','A. Drive excites extensor and flexor half-centers. Each excites two pattern formation neurons, which distribute excitation to motor neurons. In both layers, interneurons inhibit the opposing population. A commissural interneuron inhibits the opposite flexor half-center. B. During the Gait2392 trial psoas inputs excite the flexor circuit, while soleus and load inputs excite the extensor circuit. Tibialis anterior Ia inhibits the soleus motor neuron through an interneuron. The soleus motor neuron also excites a Renshaw cell that inhibits it in return.')

