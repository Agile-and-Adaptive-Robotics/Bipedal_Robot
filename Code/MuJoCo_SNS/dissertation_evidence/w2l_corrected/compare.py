from run import *
def save(file,rows):
    with (here/file).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
source=sp.parents[2]/'Documentation/Reports and Papers/Dissertation/Notes/zcode_pass_20261212/li_walker/tables/T9_li_record_timing.csv'
ref=list(csv.DictReader(source.open()))
rows=[]
for s in 'LR':
    group=[k for k in ref if k['foot']==s and k['step_period_s']]
    rows.extend(dict(trial='Li recording',side=s,detector='project',touchdown_s=float(k['touchdown_s']),period_s=float(k['step_period_s']),stance_s=float(k['stance_s']),swing_s=float(k['swing_s'])) for k in group)
for tag in ('full','zero_bias'):
    a=dict(np.load(runs/(tag+'.npz')))
    N=int(10/.002)
    for j,s in enumerate('LR'):
        force=a['load'][:N,j*2:j*2+2].sum(1)
        for th,name in [(1.e-6,'positive force'),(.05*411.0414,'five percent'),(1.e-6,'bridge one sample')]:
            flags=force>th
            if name=='bridge one sample':flags[1:-1] |= (flags[:-2]&flags[2:])
            intervals=np.flatnonzero(np.diff(np.r_[0,flags,0])).reshape(-1,2)
            valid=intervals[(intervals[:,1]-intervals[:,0])>=50]
            for (b,e),(u,v) in zip(valid,valid[1:]):
                if b*DT<=1:continue
                rows.append(dict(trial=tag,side=s,detector=name,touchdown_s=b*DT,period_s=(u-b)*DT,stance_s=(e-b)*DT,swing_s=(u-e)*DT))
save('li_intervals.csv',rows)
summary=[]
for tag,side,detector in sorted({(r['trial'],r['side'],r['detector']) for r in rows}):
    subset=[r for r in rows if (r['trial'],r['side'],r['detector'])==(tag,side,detector)]
    p,st,sw=[np.array([r[k] for r in subset]) for k in ['period_s','stance_s','swing_s']]
    sm=dict(trial=tag,side=side,detector=detector,n=len(p),period_s=p.mean(),stance_s=st.mean(),swing_s=sw.mean(),duty=st.mean()/p.mean(),min_period_s=min(p),max_period_s=max(p))
    summary.append(sm)
    print(tag,side,detector,len(p),np.round([p.mean(),st.mean(),sw.mean(),min(p),max(p)],3))
save('li_comparison.csv',summary)
check('Comparison with the Li recording, 1–10 s and 100 ms minimum contiguous contact')


