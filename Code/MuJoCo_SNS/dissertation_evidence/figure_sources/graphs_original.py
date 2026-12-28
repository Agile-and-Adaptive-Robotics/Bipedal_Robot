from pathlib import Path
import json,re,sys,os
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
base=Path(__file__).resolve().parent
U=base/'src'
if not U.is_dir():U=base.parent/'src'
S=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal')
c=['#193e86','#a75400','#343434']
ink='#152e43'
mpl.rcParams.update({'font.family':'Arial','font.size':10.7,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'axes.edgecolor':'#658096','axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':3,'ytick.major.size':3})
def save(fig,name,appendix,alt):
 p=U/'figs'/appendix
 fig.savefig(p/(name+'.pdf'),facecolor='white')
 fig.savefig(base/(name+'.png'),dpi=152)
 (p/(name+'_alt.txt')).write_text(alt+'\n',encoding='utf-8')
def line(k):
 return dict(lw=[1.6,1.55,1.65][k],ls=['-','--',':'][k],color=c[k],marker=['o','s','^'][k],ms=4.6,markeredgewidth=.65,markerfacecolor='white' if k==1 else c[k])
def box(a):
 a.set_axisbelow(True);a.grid(axis='y',color='#d6e1e7',lw=.52)
t=(U/'chapters/96-AppendixE.tex').read_text('utf8')
rows=re.findall(r'^\\ang\{(-?\d+)\} & ((?:-?[\d.]+ & ){4}-?[\d.]+) ',t,re.M)
assert len(rows)==10
x,v,u,r,vm,m=np.array([[float(i)]+[float(h) for h in z.split(' & ')] for i,z in rows]).T
fig=plt.figure(figsize=(6.45,3.16))
for i,sub in enumerate(('Rectus femoris','Vastus medialis')):
 a=fig.add_axes([.108+i*.48,.31,.389,.55])
 a.set(xlim=(-126,16),ylim=(-42,82),xticks=[-120,-90,-60,-30,0],yticks=np.arange(-40,81,20))
 box(a);a.axhline(0,color='#768996',lw=.8)
 for k,z in enumerate(([v,u,r],[vm,m])[i]):a.plot(x,z,**line(k))
 fig.text(.019+i*.50,.936,['(A)','(B)'][i],weight=700,fontsize=11.4)
 fig.text(.307+i*.48,.936,sub,weight=700,fontsize=11.4,ha='center')
 if not i:a.set_ylabel('Moment arm (mm)',labelpad=2)
 a.set_xlabel('Knee angle (°)',labelpad=1.5)
fig.legend([Line2D([],[],**line(i)) for i in range(3)],['OpenSim','Converted path','Rerouted path'],loc='lower center',frameon=False,ncol=3,bbox_to_anchor=(.5,-.005),handlelength=2.4,columnspacing=1.55)
save(fig,'quadriceps_paths','96-AppendixE','The converted rectus femoris changes from extension to flexion between −45 and −30 degrees. Rerouting it through the vastus medialis guide keeps its moment arm positive. Both revised paths exceed the OpenSim moment arm near knee extension.')
data=json.loads((S/'fsa_results/fsa_backsolve.json').read_text())['rank_selection']
z=np.load(S/'fsa_results/fsa_backsolve.npz',allow_pickle=False)
fig=plt.figure(figsize=(6.45,5.65))
fig.text(.016,.967,'(A)    Number of recruitment patterns per leg',weight=700,fontsize=11.5)
a=fig.add_axes([.139,.647,.82,.28])
box(a);a.set(xticks=np.arange(1,9),yticks=[20,40,60,80,100],ylim=(15,103),xlim=(.8,8.2))
a.axvspan(5.78,6.22,color='#dee5f0',zorder=-1);a.axhline(90,lw=1,ls=':',color=c[2],label='90% criterion')
for k,s in enumerate('rl'):
 pts=data['curves'][s]
 a.plot([p['rank'] for p in pts],[100*p['vaf_centered'] for p in pts],label=['Right','Left'][k],**line(k))
a.set_ylabel('Variance explained (%)',labelpad=2)
a.set_xlabel('Factorization rank',labelpad=2)
handles,labels=a.get_legend_handles_labels()
a.legend([handles[i] for i in (1,2,0)],[labels[i] for i in (1,2,0)],loc='lower right',frameon=False,ncol=3,handlelength=1.85,columnspacing=1)
for k,s in enumerate('rl'):
 left=.09+k*.50
 fig.text(.016+.50*k,.506,['(B)    Right leg','(C)    Left leg'][k],weight=700,fontsize=11.5)
 a=fig.add_axes([left,.121,.376,.36]);a.set(xlim=(0,100),xticks=[0,25,50,75,100],ylim=(-.02,6.13),yticks=np.arange(.5,6,1),yticklabels=['S'+str(i) for i in range(6,0,-1)])
 a.axvline(50,color='#4b6273',ls=':',lw=1.1)
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 for j,y in enumerate(z[s+'_pf_phase_mean'].T):
  xx=z[s+'_phase_grid']
  a.axhline(5-j,color='#c8d4dd',lw=.55)
  a.fill_between(xx,5-j,5-j+y*.93,color=c[k],alpha=.17)
  a.plot(xx,5-j+y*.93,color=c[k],lw=1.2,ls=['-','--'][k])
 a.set_xlabel('Stride phase (%)',labelpad=2)
fig.text(.5,.013,'Each row spans 0 to 1. The dotted line marks toe-off.',ha='center',fontsize=10.4)
save(fig,'syn6_rank_six','97-AppendixF','Five patterns explain at least 90 percent of centered activation variance on the right and six on the left. The common rank is six. Right and left normalized profiles S1 through S6 are factorization targets arranged between successive heel contacts with toe-off at the midpoint.')

