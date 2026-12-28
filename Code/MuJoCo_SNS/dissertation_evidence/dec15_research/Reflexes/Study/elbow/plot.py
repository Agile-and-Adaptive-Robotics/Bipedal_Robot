from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
w=Path(__file__).parent
out=w/'new_figure'
out.mkdir(exist_ok=True)
x=np.loadtxt(w/'angles.csv',delimiter=',',skiprows=1)
t,m,a,b,c,d=x.T
assert np.array_equal(a,b) and np.all(np.isfinite(x)) and len(t)==15001
assert np.allclose(m,np.minimum(.0625*t,.625)) and np.allclose([i[t>=14].mean() for i in (a,c,d)],[-.91884,-1.68839,-7.954],atol=.0001)
mpl.rcParams.update({'font.family':'Arial','font.size':10.4,'pdf.fonttype':42,'text.color':'#142e41','axes.labelcolor':'#142e41','xtick.color':'#142e41','ytick.color':'#142e41'})
fig=plt.figure(figsize=(6.14,3.16))
for x0,head in [(.003,'(A)   Increasing load'),(.413,'(B)   Forearm response')]:
 fig.text(x0,.951,head,va='top',fontsize=11.4,fontweight='bold')
im=fig.add_axes([.002,.18,.327,.705]);im.imshow(plt.imread(w/'arm.png'));im.axis('off')
p=fig.add_axes([.45,.307,.529,.493])
p.set(xlim=(0,15),ylim=(-8.65,2.4),xticks=[0,5,10,15],yticks=[-8,-6,-4,-2,0,2],ylabel='Forearm angle (°)',xlabel='Time (s)')
p.spines[['top','right']].set_visible(False)
p.spines[['left','bottom']].set_color('#91a0ab')
p.tick_params(length=2.7,pad=2)
p.grid(axis='y',lw=.5,color='#dbe2e7')
p.axvspan(10,15,color='#dfece8',lw=0,zorder=-2)
p.axvline(10,color='#758c8d',lw=.7,zorder=-1)
for pos,title in [(5,'Filling'),(12.5,'Full')]:p.text(pos,2.8,title,fontsize=10,ha='center',va='bottom')
for i,(y,col,ls,mk,label) in enumerate([(a,'#006282','-','o','Intact and without Ib'),(c,'#bf531c',(0,(3,1.6)),'s','Without II'),(d,'#565869',(0,(1.3,1.9)),'^','All synapses off')]):
 p.plot(t,y,color=col,lw=1.06,ls=ls,marker=mk,ms=3.5,mec='white',mew=.35,markevery=(420+280*i,1840),label=label)
fig.legend(*p.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.003),ncol=3,frameon=False,columnspacing=1.07,handletextpad=.42,handlelength=2.1,fontsize=10.3)
fig.savefig(out/'elbow_response.pdf')
fig.savefig(out/'elbow_response.png',dpi=180)
(out/'elbow_response_alt.txt').write_text("A. A person holds a cup with the forearm horizontal as beer pours into the cup. B. Simulated angle from horizontal during ten seconds of filling followed by five seconds at constant mass. Negative angles indicate downward rotation. With the circuit intact or Ib disabled the forearm oscillates about minus 0.92 degrees in the final second. With II disabled it oscillates about minus 1.69 degrees. Disabling every synapse leaves the arm 7.95 degrees below horizontal.",encoding='utf8')

