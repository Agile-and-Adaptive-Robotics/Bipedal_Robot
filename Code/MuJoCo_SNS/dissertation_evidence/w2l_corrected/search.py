"""Seeded bounded evolutionary search on the unchanged 100-cell circuit. No feedback from target kinematics."""
import os,sys,contextlib,io,json,csv
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import plane,run
from base import here,check,DT,np
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import median_filter
from scipy.stats import qmc
base=json.loads((here/'fit.json').read_text())
out=here/'search';out.mkdir(exist_ok=True)
spec={'heel_ib_mn':(.004,.6),'toe_plantar':(.03,2.2),'ib_hip_mn':(.03,2.2),'ib_knee_mn':(.03,2.2),'ib_ank_mn':(.03,2.2),'heel_ib_in':(.12,2.),'plantar_ib_in':(.015,.4),'heel_ib_pf':(.02,.2),'heel_ib_rg':(.02,.20),'heel_cross':(.02,.2),'ank_ext_ib_pf_in':(.01,.3),'ank_ext_ib_rg_in':(.005,.15),
'pf_mn_hipext':(.46,1.05),'pf_mn_hipflx':(.45,1.02),'pf_mn_kneeext':(.55,1.25),'pf_mn_kneeflx':(.45,.92),'pf_mn_ankext':(.42,1.20),'pf_mn_ankflx':(.41,1.20),'ia_hip_mn':(.05,.6),'ia_knee_mn':(.05,.6),'ia_ank_mn':(.05,.6)}
def params(v,keys):
 g=base['gains'].copy()
 for x,k in zip(v,keys):
    lo,hi=spec[k]
    g[k]=float(lo*(hi/lo)**x)
 return g
def summarize(record,z):
 n=len(z['root']); t=record['completed_s']; dt=.002
 x=z['root'][:,0]; h=z['root'][:,2]; phi=np.degrees(z['pitch_roll_yaw'][:,0]); W=record['W']
 start=min(1000,n//4)
 area=slice(start,None)
 load=z['load'].reshape(-1,2,2).sum(-1)/W
 on=median_filter((load>.05).astype('int8'),size=(51,1))
 tr=np.diff(on[area],axis=0)
 ev=[np.flatnonzero(tr[:,i]>0) for i in (0,1)]
 strikes=sorted((v,j) for j in (0,1) for v in ev[j])
 bad=sum(i[1]==j[1] for i,j in zip(strikes,strikes[1:]))
 periods=np.array([d*dt for u in ev for d in np.diff(u)])
 rms=lambda a:float(np.sqrt(np.mean(a*a)))
 perr=rms(periods-1.315) if len(periods)>0 else 1.
 pd=float(periods.mean()) if len(periods)>0 else None
 duty=on[area].mean(0);air=(on[area].sum(1)==0).mean()
 gaps=np.diff([i[0] for i in strikes])*dt
 herr=rms(gaps-.6575) if len(gaps)>0 else 1.
 meanP=rms(phi[area]);speed=(x[-1]-x[start])/max((n-1-start)*dt,.002)
 xx=x[area][::500]; low_speed=float(np.min(np.diff(xx))) if len(xx)>1 else speed
 peak=load[area].sum(1).max()
 sup=z['guide'][area,2].mean()/W
 pitch=rms(z['guide'][area,4])
 freq=record['timing'].get('period',0)
 loss=(6*perr+3*herr+bad*1.8+3*sum(abs(duty-.61))+12*air+1.5*max(0,.32-low_speed)+4*abs(speed-.52)+.04*meanP+.09*max(0,peak-3)+10*abs(freq-1.315)+15*sup+.04*pitch+2*max(0,(t-start*.002)/1.315-1.25-min(map(len,ev))))
 if record['reason']!='completed':
    loss=100-4*t-2*min(x[-1],2)+.045*meanP+max(0, .12-x[min(450,n-1)])*3
 if record['reason']=='invalid' or np.any(~np.isfinite(z['q'])):loss=1e4
 return dict(trial=record['settings']['tag'],t=t,reason=record['reason'],loss=float(loss),x=float(x[-1]),dx=float(x[-1]-x[start]),speed=float(speed),low_speed=low_speed,peak=float(peak),sup=float(sup),M=pitch,phi=meanP,final=float(phi[-1]),L=len(ev[0]),R=len(ev[1]),bad=bad,duty_L=float(duty[0]),duty_R=float(duty[1]),air=float(air),period=pd,perr=perr,neural=freq)
def calc(args):
 tag,mode,cfg=args
 mod=plane if mode=='plane' else run
 mod.runs=out
 with contextlib.redirect_stdout(io.StringIO()):
    record=mod.run(tag,**cfg)
 with np.load(out/(tag+'.npz')) as f:info=summarize(record,dict(f))
 (out/(tag+'.score')).write_text(json.dumps(info))
 return info
def schedule(v,keys,t,guide=None):
 return dict(base,gains=params(v,keys),dur=t,stage=5 if guide is None else 4,guide=guide)
def batch(pool,items):
 res=list(pool.map(calc,items))
 best=sorted(res,key=lambda r:r['loss'])[0]
 print(items[0][0],len(items),'end',sum(r['reason']=='completed' for r in res),'best',[(k,round(best[k],3) if type(best[k])==float else best[k]) for k in ['trial','loss','t','x','speed','L','R','bad','sup','M','phi','period']],flush=True)
 check('Batch through '+items[-1][0]+' best '+best['trial']+' t='+str(best['t']))
 return res
def evolve(pool,name,N,ng,keys,seed,mode='plane',guide=None,dur=8.):
 rng=np.random.default_rng(seed)
 ref=np.array([np.log(base['gains'].get(k,.5)/spec[k][0])/np.log(spec[k][1]/spec[k][0]) for k in keys])
 vals=qmc.LatinHypercube(len(keys),seed=seed).random(N)
 vals[N//2:]=np.clip(ref+.12*rng.normal(size=(N//2,len(keys))),0,1)
 pop=[]
 for it in range(ng):
    res=batch(pool,[(f'{name}_{it:02d}_{j:02d}',mode,schedule(v,keys,dur,guide)) for j,v in enumerate(vals)])
    pop=sorted(pop+[(r['loss'],v,r) for r,v in zip(res,vals)],key=lambda s:s[0])[:N//3]
    scale=max(.025,.13*.85**it)
    best=pop[0]
    vals=[]
    for j in range(N):
        a,b,c=[pop[k][1] for k in rng.choice(len(pop),3,replace=False)]
        u=best[1] if j%2==0 else a
        v=u+.45*(b-c) if j%3==0 else u
        d=scale*(.24 if j%4==1 else 1)
        vals.append(np.clip(v+rng.normal(0,d,len(keys)),0,1))
    if best[2]['loss']<2. and best[2]['t']>=12:break
 (here/(name+'.json')).write_text(json.dumps([z[2] for z in pop],indent=2))
if __name__=='__main__':
 (here/'bounds.json').write_text(json.dumps(spec,indent=2))
 check('Parallel sagittal guide only. Search 12 ground-only conductances then 21 including PF to MN and Ia. Log-space Latin hypercube, then selection and mutation. Max 240 in this block.')
 with ProcessPoolExecutor(9) as pool:
    evolve(pool,'sens',18,4,list(spec)[:12],123)
    evolve(pool,'motor',24,7,list(spec),234,dur=12.)
