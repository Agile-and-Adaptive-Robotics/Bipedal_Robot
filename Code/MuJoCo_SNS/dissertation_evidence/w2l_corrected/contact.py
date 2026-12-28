from run import *
from scipy.ndimage import median_filter
def contact(tag):
    r=json.loads((runs/(tag+'.json')).read_text())
    a=np.load(runs/(tag+'.npz'))
    l=a['load'].reshape((-1,2,2)).sum(2)
    st=median_filter((l>.05*r['W']).astype(np.int8),size=(51,1))
    sw=st[1000:]
    result=dict(no_support=float(np.mean(sw.sum(1)==0)),double=float(np.mean(sw.sum(1)==2)),duty=sw.mean(0).tolist())
    strikes=[];times=[];gaps=[]
    for j,side in enumerate('LR'):
        ev=np.flatnonzero(np.diff(sw[:,j])>0)+1
        to=np.flatnonzero(np.diff(sw[:,j])<0)+1
        strikes.extend((int(k),side) for k in ev)
        times.extend(np.diff(ev)*DT)
        gaps.extend([(h-to[to<h][-1])*DT for h in ev if np.any(to<h)])
        result[side]=dict(touch=(ev*DT+2).tolist(),leave=(to*DT+2).tolist(),cycles=max(0,len(ev)-1),period=np.mean(np.diff(ev)*DT) if len(ev)>=2 else None)
    seq=''.join(s for k,s in sorted(strikes))
    alt=bool(seq) and 'LL' not in seq and 'RR' not in seq
    rms=lambda arr,goal:np.mean((np.array(arr)-goal)**2)**.5 if len(arr)>0 else 1.e3
    result.update(alternating=alt,sequence=seq,intervals=times,swings=gaps,dx_after_2m=a['root'][-1,0]-a['root'][1000,0])
    loss=r['timing'].get('loss',1000)+rms(times,1.315)/.035+rms(gaps,.5)/.07+25*result['no_support']+10*(not alt)+r['mean_support']+100*(min(result[s]['cycles'] for s in 'LR')<3)
    result.update(loss=float(loss),tag=tag)
    (here/('contact_'+tag+'.json')).write_text(json.dumps(result,indent=2))
    print(tag,seq,'loss',round(loss,3),'stance',np.round(result['duty'],2),'air',round(result['no_support'],3),'swing',np.round(gaps,2),flush=True)
    return result

