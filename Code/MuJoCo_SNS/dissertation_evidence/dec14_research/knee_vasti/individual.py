from summarize import load, diff, W
import csv, sys, numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
figures_only='--figures-only' in sys.argv
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'font.size':12,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':'#153549','xtick.color':'#344e5b','ytick.color':'#344e5b','text.color':'#153549','axes.titlecolor':'#153549','axes.titleweight':'bold','axes.titlesize':14})
tags=('VM','VL','VI','flex')
names=['Vastus medialis','Vastus lateralis','Vastus intermedius','Biceps femoris, short head']
colors=['#005e85','#b84817','#168061','#654481']
t0=load('control')
t=t0['t']
pulse=diff('ia')
index=t==30
assert index.sum()==1
ii=t==0
rows=[]
for case in ['ia','ii','ib','flex','torque']:
    d=diff(case)
    for m,name in zip(tags,names):
        rows.append([case,name,t0['F_'+m][ii].item(),t0['T_'+m][ii].item()]+[d[k+'_'+m][index].item() for k in ['V_MN','A','F','T']])
if not figures_only:
    with (W/'individual_muscles.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['trial','muscle','control_force_N','control_extension_moment_Nm','dMN_30ms_mV','dActivation_30ms_fraction','dForce_30ms_N','dExtensionMoment_30ms_Nm']);w.writerows(rows)
fig,ax=plt.subplots(2,2,figsize=(11.6,7.35));fig.subplots_adjust(left=.11,right=.975,bottom=.235,top=.932,hspace=.48,wspace=.37)
fig.align_ylabels()
spec=[('Motor neuron voltage','V_MN',1,'Change (mV)'),('Muscle force','F',1,'Change (N)'),('Knee extension moment','T',1,'Change (N·m)'),('Knee extension','th',-180/np.pi,'Change (°)')]
ls=['-','--',(0,(2,1.3)),(0,(5,2,1,2))];marks='os^D'
handles=[]
for k,(a,(heading,key,scale,ylabel)) in enumerate(zip(ax.flat,spec)):
    end=400 if k==3 else 160
    a.axvspan(0,30,color='#f0e9d8',zorder=-4)
    a.axhline(0,color='#93a5ad',lw=.85,zorder=-3)
    a.grid(axis='y',lw=.6,color='#dbe5e9',zorder=-4)
    a.tick_params(length=0,pad=5)
    title=a.set_title(heading,loc='left',pad=9)
    bounds=a.get_position()
    a.annotate(f'({"ABCD"[k]})',xy=(bounds.x0-.10,bounds.y1),xycoords=fig.transFigure,
               xytext=(0,9),textcoords='offset points',ha='left',va='baseline',
               fontsize=title.get_fontsize(),fontweight='bold')
    a.set_ylabel(ylabel)
    a.set_xlim(-5,end);a.set_xticks(np.linspace(0,end,5))
    if k>1:a.set_xlabel('Time after pulse onset (ms)')
    keep=(t>=-6)&(t<=end)
    if k==3:
        a.plot(t[keep],pulse[key][keep]*scale,lw=2.2,color='#17384b')
        peak=np.argmax(-pulse[key][keep])
        a.plot(t[keep][peak],pulse[key][keep][peak]*scale,'o',ms=6,color='#17384b')
        a.annotate('%.3f° at %.1f ms'%(pulse[key][keep][peak]*scale,t[keep][peak]),xy=(t[keep][peak],pulse[key][keep][peak]*scale),xytext=(6,-47),textcoords='offset points',va='center',arrowprops=dict(arrowstyle='-',color='#617783',lw=1.0,shrinkB=5))
    else:
        for i,m in enumerate(tags):
            if k==0 and i in (1,2):continue
            l=a.plot(t[keep],pulse[key+'_'+m][keep]*scale,lw=1.9,color=colors[i],ls=ls[i],marker=marks[i],ms=5,markevery=(24+16*i,84),mec='white',mew=.55,label=names[i])[0]
            if k==1:handles.append(l)
        if k==0:a.text(.40,.90,'All three vasti coincide',transform=a.transAxes,fontsize=11,color=colors[0])
    a.margins(y=.13)
fig.legend(handles=handles,ncol=4,loc='lower center',bbox_to_anchor=(.5,.055),frameon=False,columnspacing=1.3)
fig.text(.5,.023,'Shading marks a 2 nA pulse to the extensor Ia neuron. Each trace shows the change from the undisturbed trial.',ha='center',fontsize=11.5)
fig.savefig(W/'three_vasti.pdf');fig.savefig(W/'three_vasti.png',dpi=130)
if not figures_only:
    (W/'three_vasti_alt.txt').write_text('The three vastus motor neuron voltage traces coincide. A 30 ms extensor Ia pulse raises force most in vastus lateralis. Each muscle increases its knee extension moment. The knee reaches 1.306 degrees of extension relative to control at 161.5 ms.',encoding='utf8')
