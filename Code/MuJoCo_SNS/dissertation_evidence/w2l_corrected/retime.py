from baseline import *
from concurrent.futures import ProcessPoolExecutor
def single(arg):
    tag,stage,params=arg
    return run(tag,stage,**params)
def settings(old):return {k:v for k,v in config(old).items() if k not in ('tag','stage')}
def pulse(tag):
    x=np.load(runs/(tag+'.npz'))
    onset=on(x['V'][:,x['cell'].tolist().index('R Hip MN flx')])
    t=float((onset[onset>=1500][0]+30)*DT)
    return ['hip_R',round(t,3),round(t+.060,3),config('stage2_R')['pert'][3]]
if __name__=='__main__':
    check('Timing objective as in previous experiment. Vary only common slow gate time against period 1.315 s, onset separation 0.50 s and bilateral phase 0.5. Maximum 1200 optimization trials including support search. Stop on invalid, pitch above 35 degrees or trunk drop of 0.1 m. Track finalists independently.')
    with ProcessPoolExecutor(max_workers=6) as pool:
        x=list(pool.map(single,[(f'time{i}',1,dict(settings('tune_3'),tau=t)) for i,t in enumerate([.203,.207,.209,.210,.211,.213])]))
        winner=min(x,key=lambda s:s['timing']['loss'])
        for ext in ['json','npz']:
            import shutil
            shutil.copy2(runs/(winner['settings']['tag']+'.'+ext),runs/('fit_air.'+ext))
        top=winner['settings']['tau']
        r=winner['settings']['tag']
        check('fit_air is a copy of '+r+' for the selected timing; counted only once. Tau='+str(top))
        ans=json.loads((runs/'fit_air.json').read_text());ans['settings']['tag']='fit_air';ans['source_trial']=r
        (runs/'fit_air.json').write_text(json.dumps(ans,indent=2))
        tests=[('fit_stage2','stage2'),('fit_off','s2_off'),('fit_full','full'),('fit_zero','zero_bias'),('fit_stage5','stage5')]
        args=[(tag,config(old)['stage'],dict(settings(old),tau=top)) for tag,old in tests]
        c4=dict(settings('zero_bias'),tau=top)
        (here/'fit.json').write_text(json.dumps(c4,indent=2))
        args+= [(k,4,dict(c4,guide=list(v))) for k,v in [('fit_pitch',[0,0,450,60]),('fit_lift',[12000,900,0,0]),('fit_half',[6000,450,225,30]),('fit_quarter',[3000,225,112.5,15])]]
        for a in pool.map(single,args):
            if a['settings']['stage']>=4 and a['reason']=='completed':contact(a['settings']['tag'])
        list(pool.map(single,[(tag+'_R',st,dict(params,pert=pulse(tag))) for tag,st,params in args[:2]]))
    check('Stage 2 validation and ground guide tests complete')
