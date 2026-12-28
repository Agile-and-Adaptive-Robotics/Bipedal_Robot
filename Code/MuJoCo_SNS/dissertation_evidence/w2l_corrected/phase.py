"""Local FSA validation from recorded states only. Does not advance the controller or mechanical model."""
from base import *
from fsa_transfer.network import from_sns
from dataclasses import replace
from importlib.util import spec_from_file_location,module_from_spec
from collections import defaultdict

def rows(name,records):
    with (here/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
def get(tag):
    archive=tag.startswith('prior_')
    d=here.parent/'variant' if archive else here
    file=d/'runs'/tag.removeprefix('prior_')
    if not archive and not file.with_suffix('.npz').exists():
        file=d/'search'/tag
    cfg=json.loads(file.with_suffix('.json').read_text())['settings']
    a=dict(np.load(file.with_suffix('.npz')))
    assert a['dt']==DT and np.isfinite(a['V']).all()
    return a,cfg
def compile_trial(tag,cfg):
    if not tag.startswith('prior_'):return circuit(cfg['tau'],**cfg['gains'])
    spec=spec_from_file_location('prev',here.parent/'variant'/'variant.py')
    old=module_from_spec(spec);spec.loader.exec_module(old)
    g=dict(cfg['gains'])
    custom={k:g.pop(k) for k in old.DEFAULT if k in g}
    BW.NAP['tau_max_h']=cfg['tau']
    return old.variant(BW.build(template_key='bilateralrg2',ib_ports=True,gains=g),BW,custom)
def align(net,v,h):
    # Inactive side for exact threshold/saturation, leave every other potential unaltered.
    q=v.copy()
    assert np.all(net.synapses[:,3]==0) and np.all(net.synapses[:,4]==5)
    q[q==0]=-1.e-13;q[q==5]=5.+1.e-13
    lin=net.linearize(q)
    nv=len(v)
    for p,ch in enumerate(net.channels):
        i=ch.cell
        m,g=ch.gates
        assert g.fixed and m.tau==0 and g.power==m.power==1
        x=m.steady(q[i]);diff=h[p]-lin.state[nv+p]
        lin.K[i,i]+=ch.conductance*diff*(x-(ch.reversal-q[i])*m.slope*x*(1-x))
        lin.state[nv+p]=h[p]
    return lin
def discrete(net,v,h,dt):
    # Fixed-tau backend evaluates sodium current with the new, not old, inactivation gate.
    hp=h+dt*np.array([(ch.gates[1].steady(v[ch.cell])-h[p])/ch.gates[1].tau for p,ch in enumerate(net.channels)])
    lin=align(net,v,hp)
    nv=len(v)
    lin.K[:nv]-=dt*(lin.K[:nv,nv:]/lin.mass[nv:])@lin.K[nv:]
    return lin
def independent(c,V,h,gid,dt):
    # Complex-step differentiation of the local current balance, using compiled arrays directly.
    # Choose the inactive derivative at each corner. External currents have zero derivative.
    nv=len(V);eps=1.e-30
    allx=np.r_[V,h]
    X=allx[:,None]+1j*eps*np.eye(len(allx))
    v=X[:nv];b=X[nv:]
    post,pre=np.nonzero(c.g_max_non);ij=(post,pre)
    ratio=(v[pre]-c.e_lo[ij][:,None])/(c.e_hi[ij]-c.e_lo[ij])[:,None]
    op=np.where(ratio.real<=0,0.,np.where(ratio.real>=1,1.,ratio))
    syn=c.g_max_non[ij][:,None]*op*(c.del_e[ij][:,None]-v[post])
    I=-c.g_m[:,None]*(v-c.V_rest[:,None])
    np.add.at(I,post,syn)
    f=lambda x:x[0,gid,None]
    a=1/(1+f(c.k_a)*np.exp(f(c.slope_a)*(f(c.e_a)-v[gid])))
    bi=1/(1+f(c.k_b)*np.exp(f(c.slope_b)*(f(c.e_b)-v[gid])))
    I[gid]+=f(c.g_ion)*a*(b+dt*(bi-b)/f(c.tau_max_b))*(f(c.e_ion)-v[gid])
    return -np.vstack([I,bi-b]).imag/eps
def onset(v):
    return np.flatnonzero((v[:-1]<=2)&(v[1:]>2))+1
def stats(a):
    return [float(np.mean(a)),float(np.std(a))] if len(a) else [None,None]
def timing(tag,a,n,out,events):
    V=a['V'];begin=round(2/DT)
    for ix,side in enumerate('LR'):
        name=lambda group:side+' '+group
        ons=lambda label:onset(V[:,n.idx[name(label)]])
        for part in ['RG','Hip PF','Knee PF','Hip MN','Knee MN','Ank MN']:
            row=dict(trial=tag,side=side,location=part)
            for action in ('flx','ext'):
                rg=ons('RG '+action);rg=rg[rg>=begin]
                ids=ons(part+' '+action);ids=ids[ids>=begin]
                delays=[];missing=0;dups=0
                for start,stop in zip(rg,rg[1:]):
                    # The same command cannot precede its cause. Count extra or absent events explicitly.
                    pair=ids[(ids>=start)&(ids<stop)]
                    if len(pair)==1:delays.append((pair[0]-start)*DT*1000)
                    elif not len(pair):missing+=1
                    else:dups+=1
                    events.append(dict(trial=tag,side=side,part=part,action=action,RG_onset_s=start*DT,next_RG_s=stop*DT,n=len(pair),target_onset_s=pair[0]*DT if len(pair)==1 else None,delay_ms=delays[-1] if len(pair)==1 else None))
                period=stats(np.diff(ids)*DT)[0]
                row.update({action+'_n':len(ids),action+'_period_s':period,action+'_Hz':1/period if period else None,
                            action+'_mean_onset_delay_ms':stats(delays)[0],action+'_sd_ms':stats(delays)[1],
                            action+'_matched':len(delays),action+'_missing':missing,action+'_multiple':dups})
            out['timing.csv'].append(row)
        for j,joint in enumerate(['Hip','Knee','Ank']):
            q=np.degrees(a['q'][begin:,4*ix+j])
            x=q-q.mean();lag=np.arange(400,min(len(q)//2,900)+1)
            ac=np.array([np.corrcoef(x[:-k],x[k:])[0,1] for k in lag])
            T=lag[ac.argmax()]*DT
            out['joint_periods.csv'].append(dict(trial=tag,side=side,joint=joint,period_s=T,Hz=1/T,autocorrelation=max(ac),min_deg=q.min(),max_deg=q.max(),range_deg=np.ptp(q),rms_deg=np.mean(x**2)**.5))
def phase_samples(a,n,side):
    ons=lambda lab:onset(a['V'][:,n.idx[side+' RG '+lab]])
    e,b=ons('flx'),ons('ext');e=e[e>=1000]
    good=[(i,j,b[(b>i)&(b<j)]) for i,j in zip(e,e[1:]) if np.sum((b>i)&(b<j))==1]
    if not good:return []
    i,j,u=good[-1];k=u[0]
    return [(ph,s,mode,float((j-i)*DT)) for ph,s,mode in [('E_to_F',i,'flx'),('flexion',(i+k)//2,'flx'),('F_to_E',k,'ext'),('extension',(k+j)//2,'ext')]]
def check_pair(lin,dlin,src,dst,P):
    fn=lin.transfer(src,dst);fd=dlin.transfer(src,dst)
    omega=2j*np.pi/P
    zs=[0,omega,2*omega];ws=[np.expm1(z*DT)/DT for z in zs]
    h=[fn.evaluate(z) for z in zs];hd=[fd.evaluate(z) for z in ws]
    ec=max(abs(y-fn.full(z)) for y,z in zip(h,zs))
    ed=max(abs(y-fd.full(z)) for y,z in zip(hd,ws))
    assert ec<1.e-8 and ed<1.e-8
    return dict(source=src,target=dst,source_to_target_DC=h[0].real,source_to_target_abs=abs(h[1]),phase_deg=np.angle(h[1],deg=True) if h[1] else None,source_to_target_abs_2ms=abs(hd[1]),local_states=len(fn.active),full_transfer_error=ec,discrete_transfer_error=ed),fn
def analyse(tag,out,example):
    a,cfg=get(tag)
    n=compile_trial(tag,cfg)
    assert sorted(n.idx,key=n.idx.get)==list(a['cell'])
    c=n.compiled
    net=from_sns(c,names=list(a['cell']),time_unit='s')
    assert [ch.cell for ch in net.channels]==a['gates'].tolist()
    timing(tag,a,n,out,out['onsets.csv'])
    mu={k['name']:k for k in json.loads((here/'w2l_li_muscles.json').read_text())['muscles']}
    for side,other in (('L','R'),('R','L')):
        samples=phase_samples(a,n,side)
        if not samples:raise ValueError(f'No complete post-settling cycle: {tag}, {side}')
        for phase,i,k,P in samples:
            v=a['V'][i];h=a['gate'][i]
            lin=align(net,v,h);dlin=discrete(net,v,h,DT)
            jac=abs(independent(c,v,h,a['gates'],0.)-lin.K).max()
            jacd=abs(independent(c,v,h,a['gates'],DT)-dlin.K).max()
            assert max(jac,jacd)<1.e-9,(jac,jacd)
            pref=dict(trial=tag,side=side,phase=phase,t_s=i*DT,cycle_s=P)
            out['phase_states.csv'].append(dict(**pref,**dict(zip(a['cell'],v)),**{a['cell'][j]+' gate':y for j,y in zip(a['gates'],h)}))
            for joint in ('Hip','Knee','Ank'):
                pf='Hip' if joint=='Hip' else 'Knee'
                dst=f'{side} {joint} MN {k}';u=n.idx[dst]
                p=list(a['mn']).index(u);m=mu[a['muscles'][p]]
                vm=v[u]
                act=1/(1+np.exp(m['sigmoid_c']*(m['sigmoid_a']-a['vm'][i,p])))
                TL=max(0,1-((a['L'][i,p]-m['L0'])/m['Lwidth'])**2)
                total=m['Kse']+m['Kpe']
                slope=TL*m['Kse']/total*m['sigmoid_b']*m['sigmoid_c']*.008*act*(1-act)
                if not 0<vm<5 or not 0<a['force'][i,p]<m['Tmax']:slope=0
                arm=a['arm'][i,p]
                for src in [f'{side} RG {k}',f'{side} {pf} PF {k}']:
                    tr,fn=check_pair(lin,dlin,src,dst,P)
                    y=arm*slope/(1+2j*np.pi/P*m['B']/total)
                    out['transfer.csv'].append(dict(**pref,**tr,input_mV=v[n.idx[src]],output_mV=vm,dF_dVm_static_N_per_mV=slope,moment_arm_m=arm,torque_Nm=arm*a['force'][i,p],gain_Nm_per_mV=abs(y)*tr['source_to_target_abs'],Jacobian_error=jac,discrete_Jacobian_error=jacd))
                    if side=='L' and joint=='Hip' and src.endswith('PF flx') and tr['source_to_target_abs']>0:
                        example[tag]=dict(**pref,**tr,definitions={str(k):str(v) for k,v in fn.definitions.items()},result=str(fn.result),values={str(k):v for k,v in fn.values.items()})
            # Direct versus indirect effects of the changed crossed connection.
            src=f'{side} ext CIN'
            for label in ('RG ext IN','RG ext','RG flx'):
                dst=f'{other} {label}'
                tr,_=check_pair(lin,dlin,src,dst,P)
                j=n.idx[src];r=n.idx[dst]
                conductance=c.g_max_non[r,j]*np.clip(v[j]/5.,0,1)
                out['crossed_transfer.csv'].append(dict(**pref,**tr,input_mV=v[j],output_mV=v[r],direct_g_uS=conductance,direct_I_nA=conductance*(c.del_e[r,j]-v[r])))
if __name__=='__main__':
    args=sys.argv[1:]
    prefix='additional_' if args[:1]==['--addendum'] else ''
    selected=(args[1:] if prefix else args) or json.loads((here/(prefix+'fsa_trials.json')).read_text())
    out=defaultdict(list);example={}
    for tag in selected:
        analyse(tag,out,example)
        for name,records in out.items():rows(prefix+name,records)
        print('validated',tag,len(out['transfer.csv']),flush=True)
    (here/(prefix+'hip_example.json')).write_text(json.dumps(example,indent=2))
    (here/(prefix+'fsa_trials.json')).write_text(json.dumps(selected,indent=2))
    for filename in ('transfer.csv','crossed_transfer.csv'):
        r=out[filename]
        print(filename,len(r),sum(t['source_to_target_abs']>0 for t in r),max(t['full_transfer_error'] for t in r),max(t['discrete_transfer_error'] for t in r))
    print('Jacobian',max(t['Jacobian_error'] for t in out['transfer.csv']),max(t['discrete_Jacobian_error'] for t in out['transfer.csv']))
