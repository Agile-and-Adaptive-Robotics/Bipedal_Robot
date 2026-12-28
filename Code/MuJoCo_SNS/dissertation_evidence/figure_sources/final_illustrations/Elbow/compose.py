"""Compose the archived SNS-GUI arm circuit, arm illustration, and response as one figure.
The arm is a conceptual cutaway. The diagram uses the SNS-GUI export, reflected to match
the positions of the two artificial muscles. No controller or simulation is changed."""
from pathlib import Path
from collections import Counter
import json, numpy as np
import matplotlib as mpl
mpl.use('Agg')
mpl.rcParams.update({'font.family':'Arial','font.size':10.4,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','text.color':'#142e41','axes.labelcolor':'#142e41','xtick.color':'#142e41','ytick.color':'#142e41','axes.linewidth':.72,'path.simplify':False})
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Ellipse,Circle
from matplotlib.lines import Line2D
w=Path(__file__).resolve().parent
layout=json.loads((w/'arm_ii_sns_gui_layout.json').read_text())
circuit=json.loads((w/'arm_ii.json').read_text())
assert len(circuit['neurons'])==14 and len(circuit['synapses'])==16
assert Counter(s['Esyn_mV'] for s in circuit['synapses'])=={0:10,-72:6}
assert set(n['name'] for n in circuit['neurons'])==set(layout['neurons'])
assert set(s['src']+'_to_'+s['dst'] for s in circuit['synapses'])==set(layout['wires'])
t,m,a,b,c,d=np.loadtxt(w/'angles.csv',delimiter=',',skiprows=1).T
assert np.array_equal(a,b) and np.isfinite([t,m,a,b,c,d]).all() and len(t)==15001
assert np.allclose(m,np.minimum(.0625*t,.625)) and np.allclose([i[t>=14].mean() for i in (a,c,d)],[-.91884,-1.68839,-7.954],atol=.0001)
W,H=456,494
fig=plt.figure(figsize=(W/72,H/72),facecolor='white')
ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(H,0));ax.axis('off')
ink='#152e43';sea='#193e86';rust='#894505';gray='#9db2bc'
def label(x,y,s,size=10.4,weight='normal',ha='center',color=ink,**kw):
 ax.text(x,y,s,fontsize=size,ha=ha,va='center',color=color,weight=weight,zorder=12,**kw)
def wire(xy,color=ink,lw=.94,z=4,halo=True):
 x,y=zip(*xy)
 if halo:ax.plot(x,y,color='white',lw=lw+2.2,solid_joinstyle='round',solid_capstyle='butt',zorder=z)
 ax.plot(x,y,color=color,lw=lw,solid_joinstyle='round',solid_capstyle='butt',zorder=z+.2)
def connect(xy,kind='signal',col=sea,z=5):
 P=np.array(xy[-1],float);dxy=P-np.array(xy[-2]);u=dxy/np.linalg.norm(dxy);v=np.array([-u[1],u[0]])
 if kind=='exc':
  Q=P-u*6.15;wire([*xy[:-1],Q],col,z=z)
  ax.add_patch(Polygon([P+3.15*v,P-3.15*v,Q],facecolor='white',edgecolor=col,linewidth=.98,zorder=10))
 elif kind=='inh':
  Q=P-2.75*u;wire([*xy[:-1],Q],col,z=z)
  ax.add_patch(Circle(Q,3,color=col,lw=.55,zorder=10))
 else:
  Q=P-6*u;wire([*xy[:-1],P-u*3.2],col,lw=1.12,z=z)
  ax.add_patch(Polygon([P,Q+2.62*v,Q+1.2*u,Q-2.62*v],facecolor=col,edgecolor=col,linewidth=.72,zorder=10))
def receptor(cx,cy,rx,txt):
 q=np.linspace(-1,1,91);a=10*(1-abs(q)**4)**.72
 xy=np.array([cx+rx*np.r_[q,q[::-1]],cy+np.r_[a,-a[::-1]]]).T
 ax.add_patch(Polygon(xy,closed=True,fc='#eef2ff',ec=sea,lw=.87,zorder=9))
 label(cx,cy,txt,10.2,'bold',color=sea)
# Mirror the complete SNS-GUI neural geometry about the sagittal view's centerline.
sx=W/1440; sy=.240
# Shorten gaps between rows while preserving each terminal at the node boundary.
def pt(x,y):
 offset=np.interp(y,[168,226,292,362,431,497],[8,4,4,-1,-1,-6])
 return W-x*sx,offset+sy*y
pos=layout['positions']
centers={n:pt(x,y) for n,x,y in zip(pos[:14],pos[14:28],pos[28:])}
inkfill={'motor':'#ffd49b','int':'#fff4b9','sense':'#dce3ff'}
label(1,7,'(A)   Elbow reflex during filling',11.7,'bold','left')
for left in [True,False]:
 x=125.4 if left else W-125.4
 label(x,22,'Triceps' if left else 'Biceps',11.1,'bold')
for i,s in enumerate(circuit['synapses']):
 name=s['src']+'_to_'+s['dst']
 points=[pt(*q) for q in layout['wires'][name]]
 if name.startswith('SN_Ia_') and s['dst'].startswith('MN_'):
  # Align the wide end of the excitatory terminal with the ellipse tangent.
  end=np.asarray(points[-1]);ctr=np.asarray(centers[s['dst']])
  normal=(end-ctr)/np.array([(70*sx)**2,(33*sy)**2])
  points.insert(-1,end+10*normal/np.linalg.norm(normal))
 connect(points,'exc' if s['Esyn_mV']==0 else 'inh',ink,z=3+i*.25)
for key,n in layout['neurons'].items():
 x,y=centers[key]; rx=n['r']*sx
 ax.add_patch(Ellipse((x,y),2*rx,sy*66,fc=inkfill[n['kind']],ec=ink,lw=.86,zorder=8))
 label(x,y,n['text'],10.2 if n['kind']=='int' else 10.6,'bold')
# Bare illustration has no signal lines. Connect the motor neurons to the actual BPAs.
x0,y0,L=205.5,139,166
ax.imshow(plt.imread(w/'actuators.png'),extent=(x0,x0+L,y0+L,y0),aspect='auto',zorder=0)
for left in [True,False]:
 X=lambda x:x if left else W-x
 for yy,tag in [(135,'Ia'),(259,'II')]:
  y=pt(0,yy)[1]
  receptor(X(58),y,28.5,'Spindle')
  connect([(X(86.5),y),(X(107.6),y)])
 receptor(X(61.43),121,20.8,'GTO')
 connect([(X(61.43),111),(X(61.43),102.44)])
# Ia senses angle and rate, II only angle. Return begins at the elbow axis.
pivot=x0+L*.13; end=y0+L*.716
for x in (4.3,W-4.3):
 x2=x+11 if x<100 else x-11
 target=29.5 if x<100 else W-29.5
 connect([(pivot,297),(x,297),(x,pt(0,135)[1]),(target,pt(0,135)[1])],z=3)
 connect([(pivot,282),(x2,282),(x2,pt(0,259)[1]),(target,pt(0,259)[1])],z=3.4)
wire([(pivot,end),(pivot,297)],sea,1.14,z=4)
for y in [282,297]:ax.add_patch(Circle((pivot,y),1.9,color=sea,lw=0,zorder=10))
label(104,275,'Angle',color=sea)
label(104,290,'Angle and angular velocity',color=sea)
# Motor commands to the two actuators and force feedback from each muscle.
connect([(216,171),(61.43,171),(61.43,131)],z=4.2)
connect([(237,171),(264,171),(264,146),(W-61.43,146),(W-61.43,131)],z=4.2)
label(86,163,'Tension',10.2,color=sea)
label(365,138,'Tension',10.2,color=sea)
connect([(125.4,129.12),(125.4,193),(211,193)],col=rust,z=7.3)
connect([(W-125.4,129.12),(W-125.4,154),(315,154),(315,193),(244,193)],col=rust,z=7.3)
label(165,185,'Triceps BPA',10.3,'bold',color=rust)
label(281,185,'Biceps BPA',10.3,'bold',color=rust)
# Key for contact symbols. Wide end at the postsynaptic membrane.
for j,(word,kind,col) in enumerate([('Excitatory','exc',ink),('Inhibitory','inh',ink),('Sensory feedback','signal',sea),('Pressure command','signal',rust)]):
 yy=207+15.3*j
 connect([(34,yy),(57,yy)],kind,col)
 label(65,yy,word,10.25,ha='left')
wire([(0,305),(W,305)],gray,.58,halo=False)
label(1,316,'(B)',11.7,'bold','left')
# Colors.m c{7} indigo and a darker orange based on c{2} for contrast on white.
# Curves differ in line style and marker shape as well as color.
blue,orange,charcoal='#0000FF','#A95700','#373737'
top,bottom=336,464
p=fig.add_axes([41/W,(H-bottom)/H,(W-53)/W,(bottom-top)/H])
p.set(xlim=(0,15),ylim=(-8.35,1.12),xticks=np.arange(0,16,2.5),yticks=[-8,-6,-4,-2,0,1])
p.set_xticklabels(['0','2.5','5','7.5','10','12.5','15'])
p.set_ylabel('Forearm angle (°)',fontsize=10.6,labelpad=3.5)
p.set_xlabel('Time (s)',fontsize=10.6,labelpad=0)
p.spines[['top','right']].set_visible(False)
p.spines[['left','bottom']].set_color('#70818b')
p.tick_params(length=2.3,pad=2.3,labelsize=10.25)
p.grid(axis='y',lw=.5,color='#d1d7de')
p.axvspan(10,15,color='#f2f2f2',lw=0,zorder=-2)
p.axvline(10,color='#727a85',lw=.8,zorder=-1)
p.axhline(0,color='#7b8792',lw=.6,zorder=.1)
for pos,title in [(5,'Cup filling'),(12.5,'Constant mass')]:
 p.text(pos,1.25,title,fontsize=10.5,ha='center',va='bottom')
for y,col,ls,mk,word,start,step in [
 (a,blue,'-','o','Intact and without Ib',665,1540),
 (c,orange,(0,(4,1.6)),'s','Without II',1010,1540),
 (d,charcoal,(0,(1.15,1.9)),'^','All synapses off',1470,1840)]:
 p.plot(t,y,color=col,lw=1.12,ls=ls,marker=mk,ms=4.35,mec='white',mew=.4,markevery=(start,step),label=word)
fig.legend(*p.get_legend_handles_labels(),loc='center',bbox_to_anchor=(.538,1-316/H),ncol=3,frameon=False,columnspacing=1.85,handletextpad=.5,handlelength=2.65,fontsize=10.5,borderaxespad=0,borderpad=0)
fig.savefig(w/'elbow_reflex_response.pdf',metadata={'Title':'Elbow reflex during filling and forearm response'})
fig.savefig(w/'elbow_reflex_response.png',dpi=172)
fig.savefig(w/'elbow_reflex_response.svg')
print('14 SNS-GUI neurons, 10 excitatory and 6 inhibitory synapses, 15,001 recorded samples.')



