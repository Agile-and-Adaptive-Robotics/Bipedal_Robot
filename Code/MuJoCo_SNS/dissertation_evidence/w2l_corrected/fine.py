from search import *
def read(tag):return json.loads((out/(tag+'.json')).read_text())['settings']
def rich(tag):
 s=json.loads((out/(tag+'.score')).read_text())
 if s['reason']!='completed':return (s['loss']+100,tag,{})
 with np.load(out/(tag+'.npz')) as a:
    v=a['V'][1000:];cells=list(a['cell'])
    mn=np.array([cells.index(s+' '+j+' MN '+p) for s in 'LR' for j in ['Hip','Knee','Ank'] for p in ('ext','flx')])
    base=np.array([cells.index(s+' RG flx') for s in 'LR'])
    mags=v[:,mn].max(0)
    amps=np.maximum(0,2.08-mags)
    # all oscillating neurons must still meet the 2 mV definition
    angle=np.degrees(np.ptp(a['q'][1000:,:],axis=0))
    R=np.maximum(0, np.array([20.,25.,8.,0.]*2)-angle)
    loss=s['loss']-(13.15 if s['neural']==0 else 0)+3*amps.sum()+.16*R.sum()+2*(s['neural']==0)
    return float(loss),tag,{'min_v':float(mags.min()),'mn':list(mags),'miss':int(sum(mags<2.0))}
def vector(tag):
 g=read(tag)['gains']
 return np.array([np.log(g[k]/spec[k][0])/np.log(spec[k][1]/spec[k][0]) for k in spec])
def fine(pool):
 pop=sorted(rich(p.stem) for p in out.glob('motor_*.score'))[:9]
 rng=np.random.default_rng(430)
 for i in range(7):
    items=[]
    for j in range(18):
        k=rng.integers(0,5) if j%3 else 0
        best,src,sig=pop[k]
        x=vector(src)
        eta=np.array([.052]*12+[.024]*6+[.06]*3)
        step=rng.normal(0,eta)
        if j%3!=2:
            dv=np.maximum(0,2.09-np.array(sig['mn']).reshape(2,6).min(0))
            step[12:18]+=rng.uniform(.05,.61)*dv
        v=np.clip(x+step,0,1)
        items.append((f'thresh_{i}_{j:02d}','plane',schedule(v,list(spec),12)))
    batch(pool,items)
    pop=sorted(pop+[rich(t[0]) for t in items])[:9]
    print('best',pop[0][0:2],pop[0][2].get('min_v'),flush=True)
    (here/'threshold.json').write_text(json.dumps(pop,indent=2))
    if pop[0][0]<1.4 and pop[0][2]['min_v']>2.02: break
if __name__=='__main__':
 check('The first batch reached 12s but some MN signals missed 2 mV. Refine using 2.08 mV peak margin and hip/knee/ankle ranges. Test previous soft lateral rail on top settings separately.')
 with ProcessPoolExecutor(9) as pool:
    better=[x['trial'] for x in json.loads((here/'motor.json').read_text())]
    batch(pool,[('rail_'+name,'free',{k:v for k,v in read(name).items() if k!='tag'}) for name in better])
    fine(pool)

