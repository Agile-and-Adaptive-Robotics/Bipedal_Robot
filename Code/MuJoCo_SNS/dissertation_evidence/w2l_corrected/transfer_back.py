"""Apply the chosen ground gains unchanged in suspension, with and without Ia and II."""
from retime import *
def main():
 cfg=json.loads((here/'final/settings.json').read_text())
 for k in ('tag','stage'):del cfg[k]
 cfg['dur']=8.
 for tag,stage in [('ground_air',1),('ground_sensory',2)]:
    run(tag,stage,**cfg)
    p=pulse(tag)
    run(tag+'_R',stage,**dict(cfg,pert=p))
    check(f'Ground gains in suspension, stage {stage}, validation pulse {p}')
def analyze():
 result=[]
 for tag in ['ground_air','ground_sensory']:
    src=json.loads((runs/(tag+'_R.json')).read_text())
    t=round(src['settings']['pert'][1]/.002)
    x,y=[dict(np.load(runs/(tag+s+'.npz'))) for s in ('','_R')]
    assert np.array_equal(x['q'][:t],y['q'][:t])
    dx=np.degrees(y['q'][t:t+657,4:7]-x['q'][t:t+657,4:7])
    print(tag,'pulse',t*.002,'RMS',np.sqrt((dx**2).mean()))
    for s in 'LR':
        for name in ['RG','Hip PF','Knee PF','Hip MN','Knee MN','Ank MN']:
            for f in ['flx','ext']:
                k=f'{s} {name} {f}'
                v=x['V'][1000:,list(x['cell']).index(k)]
                ix=on(v)
                result.append(dict(tag=tag,name=k,onsets=len(ix),period=float(np.diff(ix).mean()*.002) if len(ix)>1 else None,peak_mV=max(v),validation_hip_RMS=np.sqrt((dx[:,0]**2).mean()),validation_knee_RMS=np.sqrt((dx[:,1]**2).mean()),validation_ankle_RMS=np.sqrt((dx[:,2]**2).mean()),validation_RMS=np.sqrt((dx**2).mean())))
    print([a['name'] for a in result if a['tag']==tag and a['onsets']<2])
 with (here/'transfer_back.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
if __name__=='__main__':main();analyze()
