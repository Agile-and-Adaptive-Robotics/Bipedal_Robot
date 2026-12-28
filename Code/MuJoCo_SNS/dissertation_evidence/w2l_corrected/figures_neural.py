"""Create figures and torque sensitivity tables from saved trajectories only."""
from pathlib import Path
import numpy as np,json,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
here=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'Arial','font.size':11,'axes.titleweight':'bold','axes.titlecolor':'#173546','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
colors=['#0077BB','#CC3311','#008855']; ls=['-','--','-.']; marker=['o','s','^']
def data(k):
    path=here if not k.startswith('prior_') else here.parent/'variant'
    return dict(np.load(path/'runs'/(k.removeprefix('prior_')+'.npz')))
def start(fig,title,sub,labels,hue=None):
    fig.suptitle(title,x=.102,y=.984,ha='left',fontsize=16,weight='bold',color='#173546')
    fig.text(.103,.926,sub,ha='left',fontsize=11,color='#385765')
    legend=[Line2D([],[],ls=ls[j],marker=marker[j],ms=4,mfc='white',color=colors[j],lw=1.7,label=q) for j,q in enumerate(labels)]
    if hue:legend.append(Patch(facecolor='#EADDC5',label=hue))
    fig.legend(handles=legend,loc='upper left',bbox_to_anchor=(.095,.913),frameon=False,ncol=len(legend),handlelength=3)
def save(fig,k,alt):
    for ax in fig.axes:ax.grid(alpha=.20);ax.tick_params(labelsize=10)
    fig.subplots_adjust(left=.103,right=.977,bottom=.091,top=.815,hspace=.28,wspace=.14)
    fig.savefig(here/(k+'.pdf'))
    fig.savefig(here/(k+'.png'),dpi=160)
    (here/(k+'_alt.txt')).write_text(alt,encoding='utf8')
    plt.close(fig)
def line(ax,x,y,j):
    ax.plot(x,y,ls[j],lw=1.7,color=colors[j],marker=marker[j],ms=3,mfc='white',markevery=(19*j,111))
def onsets(v):
    return np.flatnonzero((v[1:]>2)&(v[:-1]<=2))+1
def timing():
    t=np.arange(1500,2900)*.002
    a=data('fit_air')
    fig,axs=plt.subplots(4,2,figsize=(10,8.1),sharex=True,sharey='row')
    start(fig,'Stage 1    Bilateral timing after the gate adjustment','Vertical lines mark upward 2 mV crossings in each rhythm generator. The legs are suspended.', ['Flexor','Extensor'])
    for j,s in enumerate('LR'):
        sig=lambda k:a['V'][1500:2900,a['cell'].tolist().index(f'{s} {k}')]
        for r,k in enumerate(['RG','Hip PF','Hip MN','Knee angle']):
            ax=axs[r,j]
            for z,action in enumerate(['flx','ext']):
                for u in t[onsets(sig('RG '+action))]:ax.axvline(u,color=colors[z],ls=ls[z],lw=1,alpha=.55)
                if r<3:line(ax,t,sig(k+' '+action),z)
            if r==3:ax.plot(t,np.degrees(a['q'][1500:2900,j*4+1]),color='#223D48',lw=1.8)
            ax.set_xlim(t[0],t[-1])
            if j==0:ax.set_ylabel(k+(' (mV)' if r<3 else ' (°)'))
            if r==0:ax.set_title(['Left','Right'][j],loc='left',fontsize=12)
            if r==3:ax.set_xlabel('Simulation time (s)')
    save(fig,'timing','Stage 1 left and right flexor and extensor voltages after setting the slow gate time to 210 ms. Hip PF and MN flexor onsets follow their RG by 235 and 362 ms. The knees alternate.')
def compare():
    fig,axs=plt.subplots(3,2,figsize=(10.8,7.2),sharex=True,sharey='row')
    start(fig,'Stage 1    Effect of the crossed connection on cycle timing','All traces start at the first left flexor RG onset after 2 s. Time remains in seconds for all three trials.', ['Previous connection, 187 ms','Revised connection, 187 ms','Revised connection, 210 ms'])
    for z,tag in enumerate(['prior_tune_3','same_tune_3','fit_air']):
        a=data(tag)
        series=lambda k:a['V'][:,a['cell'].tolist().index(k)]
        on=onsets(series('L RG flx'));idx=on[on>=1000][0]
        sl=slice(idx,idx+1501)
        t=np.arange(1501)*.002
        for col,side in enumerate('LR'):
            for r,k in enumerate(['RG','Hip PF','Hip MN']):
                ax=axs[r,col]
                line(ax,t,series(f'{side} {k} flx')[sl],z)
                if r==0:ax.set_title(('Left' if col==0 else 'Right')+' flexor',loc='left',fontsize=12)
                if col==0:ax.set_ylabel(k+' (mV)')
                if r==2:ax.set_xlabel('Time after left flexor RG onset (s)')
                ax.set_xlim(0,3)
    save(fig,'timing_compare','Left and right flexor potentials for the previous and revised projections at 187 ms, and the revised projection retimed to 210 ms. Electrophysiological period falls from 1.316 to 1.224 s and returns to about 1.316 s.')
def pulse():
    cases=[('Previous, 187 ms',[('prior_s2_off','prior_s2_off_R'),('prior_stage2','prior_stage2_R')]),
           ('Original pulse times',[('same_s2_off','same_s2_off_R'),('same_stage2','same_stage2_R')]),
           ('Matched phase, 187 ms',[('same_s2_off','same_phase_off_R'),('same_stage2','same_phase_R')]),
           ('Matched phase, 210 ms',[('fit_off','fit_off_R'),('fit_stage2','fit_stage2_R')])]
    records=[]
    fig,axs=plt.subplots(3,3,figsize=(11.4,7.5),sharex=True,sharey='row')
    start(fig,'Stage 2    Right leg response to a hip torque during flexion','Each trace shows the angle difference from its own unperturbed trial. The two right columns fix the pulse delay at 60 ms.', ['Sensory currents off','Sensory currents on'],'−7.96 N·m for 60 ms')
    for index,(name,pair) in enumerate(cases):
        delays=[]
        for j,(nominal,pulse_tag) in enumerate(pair):
            a,b=data(nominal),data(pulse_tag)
            k=4;force=b['torque'][:,k];ix=np.flatnonzero(force);i=ix[0]
            assert len(ix)==30 and np.all(np.diff(ix)==1) and np.all(force[ix]==force[i])
            dt=float(a['dt'])
            v=a['V'][:,list(a['cell']).index('R Hip MN flx')]; ev=onsets(v);last=ev[ev<=i][-1]
            delay=(i-last)*dt*1000
            delays.append(delay)
            y=np.degrees(b['q'][:,k:k+3]-a['q'][:,k:k+3])
            assert abs(y[:i]).max()<1e-10
            seg=y[i:i+657]
            rms=np.mean(seg**2,axis=0)**.5
            records.append(dict(control=nominal,perturbed=pulse_tag,IA_II_active=bool(j),hip_flexor_MN_onset_s=last*dt,torque_onset_s=i*dt,delay_ms=delay,duration_s=dt*len(ix),torque_Nm=force[i],window_s=len(seg)*dt,rms_deg=float(np.mean(seg**2)**.5),hip_rms_deg=rms[0],knee_rms_deg=rms[1],ankle_rms_deg=rms[2],hip_peak_abs_deg=abs(seg[:,0]).max()))
            if not index:continue
            t=(np.arange(len(y))-i)*dt
            for r,joint in enumerate(('Hip','Knee','Ankle')):
                ax=axs[r,index-1];sl=(t>=-.10)&(t<=1.314)
                if j==0:ax.axvspan(0,.06,color='#EADDC5')
                line(ax,t[sl],y[sl,r],j);ax.set_xlim(-.10,1.314);ax.set_xticks([0,.3,.6,.9,1.2])
                if index==1:ax.set_ylabel(joint+' (°)')
                if r==2:ax.set_xlabel('Time from torque onset (s)')
        if index:
            axs[0,index-1].set_title(name+'\n'+('Delay %d / %d ms'%tuple(delays) if index==1 else 'Delay 60 ms'),fontsize=11.5,loc='left')
    rows=records
    with (here/'torque_validation.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    save(fig,'response','Right hip, knee, and ankle deviations from each control after 60 ms of extension torque at the hip. The first column applies the original clock times. The other columns start the pulse 60 ms after flexor MN onset with 187 and 210 ms gate settings.')
if __name__=='__main__':timing();compare();pulse()
