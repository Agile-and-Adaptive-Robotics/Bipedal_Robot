from base import *
import itertools
def on(x):
    return np.flatnonzero(np.diff((x>2).astype(np.int8))>0)+1
def score(v,names):
    K=[f'{side} {part} {action}' for side in 'LR' for part in ('RG','Hip PF','Knee PF','Hip MN','Knee MN','Ank MN') for action in ('flx','ext')]
    E={k:on(v[:,names.index(k)]) for k in K}
    P=[]; S=[]; D=[]; N=[]
    for part in ('RG','Hip PF','Knee PF','Hip MN','Knee MN','Ank MN'):
        for s,other in [('L','R'),('R','L')]:
            a,b,c=(E[x] for x in (f'{s} {part} flx',f'{s} {part} ext',f'{other} {part} flx'))
            a=a[a>=1000]
            n=len(a)-1
            if n<1: return dict(loss=1e6,mincycles=0)
            y=[(u-t,(b[(b>t)&(b<u)]-t),(c[(c>t)&(c<u)]-t)/(u-t)) for t,u in zip(a[:-1],a[1:])]
            if any(len(s)!=1 or len(d)!=1 for p,s,d in y): return dict(loss=1e6,mincycles=0)
            P.extend([p*DT for p,s,d in y]);S.extend([s[0]*DT for p,s,d in y]); D.extend([d[0] for p,s,d in y]); N.append(n)
    p,s,d=map(np.array,(P,S,D))
    loss=float(np.sqrt(np.mean(((p-1.315)/.035)**2+((s-.50)/.07)**2+((d-.5)/.05)**2)))+(max(0,3-min(N)))*50
    return dict(loss=loss,mincycles=min(N),period=np.mean(p),swing=np.mean(s),phase=np.mean(d),period_range=[min(P),max(P)],swing_range=[min(S),max(S)],phase_range=[min(D),max(D)])
def timed(tag,tau,te,tf):
    path=here/'timing'/tag
    if path.with_suffix('.json').is_file():return json.loads(path.with_suffix('.json').read_text())
    n=circuit(tau)
    u,idx=drive(n,te,tf)
    V=np.empty((4000,len(n.idx)))
    for i in range(len(V)):
        if i in (0,5): u[idx]=10 if i==0 else 0
        V[i]=n.step(u)
    names=sorted(n.idx,key=n.idx.get)
    r=dict(tag=tag,tau=tau,te=te,tf=tf,**score(V,names))
    np.savez(path,V=V,names=names)
    path.with_suffix('.json').write_text(json.dumps(r))
    check(f'{tag} {r["loss"]:.4f} timing loss')
    return r
if __name__=='__main__':
    path=here/'timing';path.mkdir(exist_ok=True)
    p=np.load('pilot.npz')
    print('original',score(p['V'],p['names'].tolist()))
    for i,(tau,te,tf) in enumerate(itertools.product([.21],[3.,3.5,4.],[3.,4.,5.])):
        r=timed('rg%02d'%i,tau,te,tf); print(r,flush=True)
