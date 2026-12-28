"""Make a four-panel figure from the archived recordings, without simulation."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import json
folder=Path(__file__).resolve().parent
tags=['long_plane_thresh_3_08','long_free_thresh_3_08']
data=[np.load(folder/'runs'/(s+'.npz')) for s in tags]
geom=np.load(folder/('support_geometry_'+tags[0]+'.npz'))
dt=float(data[0]['dt'])
t=np.arange(len(data[0]['q']))*dt
assert len(t)==15000 and dt==.002
assert not np.any(data[0]['guide']) and not np.any(data[1]['guide'][:,[0,2,4]])
W=json.loads((folder/'runs'/(tags[0]+'.json')).read_text())['W']
plt.rcParams.update({'font.family':'Arial','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#acb9be','axes.labelcolor':'#1a3947','text.color':'#173445','xtick.color':'#435e69','ytick.color':'#435e69','axes.titleweight':'bold','axes.titlelocation':'left','axes.titlesize':13,'legend.frameon':False})
fig,ax=plt.subplots(2,2,figsize=(12.1,7.3))
fig.subplots_adjust(left=.083,right=.974,bottom=.11,top=.78,hspace=.62,wspace=.21)
fig.text(.024,.944,'Li walker   /   Stage 5 with the corrected bilateral W2L controller',size=19,weight='bold')
fig.text(.024,.90,'The trunk can translate forward and vertically, and rotate in pitch. The two trials differ in how lateral motion, roll, and yaw are constrained.',size=11)
colors=['#0077A6','#C34C18']
def trace(axis,j,tx,y):
    axis.plot(tx,y,lw=1.55,color=colors[j],linestyle='-' if j==0 else (0,(5,2)),marker='o' if j==0 else 's',mfc='white',mew=1.2,ms=4,markevery=(16+70*j,len(tx)//12))
for a in ax.flat:
    a.grid(axis='y',color='#d6e1e5',lw=.65)
    a.set_axisbelow(True)
    a.set_xlabel('Simulation time (s)')
for a in ax[0]:
    a.axvspan(0,2,fc='#e8eef1',zorder=-2)
    a.set_xlim(0,30)
for j,a in enumerate(data):
    trace(ax[0,0],j,t,a['root'][:,0]-a['root'][0,0])
    trace(ax[0,1],j,t,np.degrees(a['pitch_roll_yaw'][:,0]))
    sl=slice(2000,4001)
    trace(ax[1,0],j,t[sl],geom['load_N'][sl,j]/W)
    trace(ax[1,1],j,t[sl],geom['clearance'][sl,j]*1000)
for a in ax[1]:
    a.set_xlim(4,8)
    a.axhline(0,c='#9ab0b6',lw=.8,zorder=0)
for a,title,ylabel in zip(ax.flat,['A    Forward travel','B    Trunk pitch','C    Vertical force on each foot','D    Lowest point of each foot'],['Displacement (m)','Angle (°)','Force / model weight','Height above ground (mm)']):
    a.set_title(title,pad=9)
    a.set_ylabel(ylabel)
for j,labels in enumerate([['Sagittal plane','Compliant lateral guide'],['Left foot','Right foot']]):
    fig.legend(handles=ax[j,0].lines[:2],labels=labels,loc='center left',bbox_to_anchor=(.073,.849-.407*j),ncol=2,columnspacing=1.7,handlelength=3)
fig.text(.57,.842,'Gray shading marks the first 2 s excluded from scoring.',size=10.5)
fig.text(.57,.435,'Sagittal plane only. Negative heights show contact overlap.',size=10.5)
fig.savefig(folder/'progress.png',dpi=165)
fig.savefig(folder/'progress.pdf')
(folder/'progress_alt.txt').write_text('Thirty seconds of forward travel and bounded pitch under both lateral constraints. After two seconds the planar model advances 15.68 m and the model with compliant guidance advances 13.81 m. From four to eight seconds the feet alternate load and clear the ground. Negative heights show the modeled contact overlap.',encoding='utf8')
