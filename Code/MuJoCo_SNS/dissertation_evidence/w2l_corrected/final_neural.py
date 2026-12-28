"""Read two saved 30 s simulations. Retain the original 2 mV test alongside cycle maxima."""
from figures_neural import *

def write(name,rs):
    with (here/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]))
        w.writeheader()
        w.writerows(rs)

def final():
    ts=json.loads((here/'additional_fsa_trials.json').read_text())
    mx=[];summary=[];ph=[]
    for tag in ts:
        a=data(tag);dt=float(a['dt']); names=list(a['cell'])
        assert dt==.002
        def voltage(label):return a['V'][:, names.index(label)]
        def events(label):
            e=onsets(voltage(label));return e[e>=round(2/dt)]
        for part in ['RG','Hip PF','Knee PF']:
            for action in ['flx','ext']:
                L,R=(events(s+' '+part+' '+action) for s in 'LR')
                vals=[]
                for i,j in zip(L,L[1:]):
                    k=R[(R>=i)&(R<j)]
                    if len(k)==1:vals.append((k[0]-i)/(j-i))
                ph.append(dict(trial=tag,part=part,action=action,left_period_s=np.mean(np.diff(L))*dt,right_period_s=np.mean(np.diff(R))*dt,right_after_left_cycles=np.mean(vals),sd_cycles=np.std(vals),right_after_left_deg=360*np.mean(vals),n=len(vals),extra_or_missing=len(L)-1-len(vals)))
        for s in 'LR':
            for j in ['Hip','Knee','Ank']:
                for k in ['flx','ext']:
                    label=s+' '+j+' MN '+k
                    rg=events(s+' RG '+k)
                    mn=events(label)
                    v=voltage(label)
                    pk=[];m=[];d=[];n=[];boundary=[]
                    for i,b in zip(rg,rg[1:]):
                        q=mn[(mn>=i)&(mn<b)]
                        p=i+np.argmax(v[i:b])
                        delay=1000*dt*(p-i)
                        m.append(v[p]);d.append(delay);pk.append(p);n.append(len(q))
                        boundary.append(p in [i,b-1])
                        mx.append(dict(trial=tag,cell=label,rg_s=i*dt,next_rg_s=b*dt,original_onsets=len(q),max_mV=v[p],min_mV=v[i:b].min(),max_s=p*dt,delay_ms=delay,on_boundary=int(boundary[-1])))
                    summary.append(dict(trial=tag,cell=label,n_complete=len(m),n_exactly_one_onset=n.count(1),n_after_2s=len(mn),onset_misses=n.count(0),onset_extra=sum(np.array(n)>1),min_peak_mV=min(m),mean_peak_mV=np.mean(m),max_peak_mV=max(m),mean_peak_delay_ms=np.mean(d),sd_peak_delay_ms=np.std(d),peak_period_s=np.mean(np.diff(pk))*dt,at_boundary=sum(boundary)))
        fig,axs=plt.subplots(6,2,figsize=(10.5,11.2),sharex=True,sharey='row')
        mode='Planar joints' if 'plane' in tag else 'Compliant lateral guide'
        start(fig,mode+'    |    Stage 5 neural timing','Dotted lines mark the 2 mV event criterion. Vertical lines mark flexor and extensor RG onsets.', ['Flexor','Extensor'])
        t=np.arange(len(a['V']))*dt
        sl=t>=27.2
        for col,s in enumerate('LR'):
            axs[0,col].set_title(('Left' if s=='L' else 'Right')+' leg',loc='left',fontsize=12)
            for r,part in enumerate(['RG','Hip PF','Knee PF','Hip MN','Knee MN','Ank MN']):
                ax=axs[r,col]
                for ki,k in enumerate(['flx','ext']):
                    for e in events(s+' RG '+k):
                        if t[e]>=27.2:ax.axvline(t[e],color=colors[ki],alpha=.3,ls=ls[ki],lw=1)
                    line(ax,t[sl],voltage(s+' '+part+' '+k)[sl],ki)
                ax.axhline(2,color='#182e38',ls=':',lw=1.25)
                ax.set_xlim(27.2,30)
                if col==0:ax.set_ylabel(part.replace('Ank','Ankle')+' (mV)')
                if r==5:ax.set_xlabel('Simulation time (s)')
        save(fig,'final_'+('plane' if 'plane' in tag else 'guide'),mode+'. The last 2.8 s of the 30 s trial show alternating RG and PF potentials. Some extensor MN peaks remain below the 2 mV reference line.')
    write('final_motor_maxima.csv',mx)
    write('final_motor.csv',summary)
    write('final_phase.csv',ph)
if __name__=='__main__':final()
