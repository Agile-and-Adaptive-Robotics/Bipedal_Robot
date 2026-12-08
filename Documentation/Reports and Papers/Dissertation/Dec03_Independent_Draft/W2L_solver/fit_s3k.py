"""Fit the right-flexor timing in s3k after the bounded drive screen restores oscillation."""
import argparse,subprocess,sys,json
from pathlib import Path
import numpy as np
from solve_networks import read
p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results");a=p.parse_args()
hist=[];result={}
def save(): (a.out/"s3k_recovered.json").write_text(json.dumps(dict(history=hist,selected=result),indent=2),encoding="utf-8")
def run(tau,cap=1.,repeat=False):
    tau=round(tau,8);cap=round(cap,7);stem=f"s3k_tau{tau:.8f}"+(f"_pf{cap:.7f}" if cap!=1 else "")+"_drive4_24s"+("_repeat" if repeat else "")
    dest=a.out/(stem+".json")
    if not dest.exists() or repeat:
        cmd=[sys.executable,str(Path(__file__).with_name("solve_networks.py")),"s3k","--seconds","24","--tau",str(tau),"--drive","4","--pf-scale",str(cap),"--repo",str(a.repo),"--out",str(a.out)]
        subprocess.run(cmd+(["--repeat"] if repeat else []),timeout=60,check=True)
    t=read(dest)["timing"];h=t["lock"];ok=t["rg"]["period_s"] is not None and t["rg"]["cv"]<.1 and h["paired"]>=.75*h["cycles"] and h["resultant"]>.9
    row=dict(stem=stem,tau=tau,cap=cap,T=t["rg"]["period_s"],phase=h["phase"],eligible=ok)
    hist.append(row);save();return row
def search(lo,hi,goal,tol,key,axis,runfn):
    if not (lo["eligible"] and hi["eligible"]) or (lo[key]-goal)*(hi[key]-goal)>0:return
    for _ in range(6):
        x=lo[axis]+(goal-lo[key])*(hi[axis]-lo[axis])/(hi[key]-lo[key])
        row=runfn(x)
        if not row["eligible"]:return
        if abs(row[key]-goal)<=tol:return row
        if (lo[key]-goal)*(row[key]-goal)<=0:hi=row
        else:lo=row
def certify(row):
    chk=run(row["tau"],row["cap"],True)
    with np.load(a.out/(row["stem"]+".npz")) as x,np.load(a.out/(chk["stem"]+".npz")) as y:
        assert all(np.array_equal(x[k],y[k]) for k in x.files)
    return dict(**row,repeat_exact=True)
lo=run(.3);hi=run(.9)
for target in (1.2334,2.4668):
    row=search(lo,hi,target,.01*target,"T","tau",run)
    if row is not None:
        result[str(target)]=certify(row);save()
if "2.4668" in result:
    row=result["2.4668"];cap=4. if row["phase"]<.1 else .25
    hi=run(row["tau"],cap)
    sol=search(row,hi,.10,.005,"phase","cap",lambda x:run(row["tau"],x))
    if sol and abs(sol["T"]/2.4668-1)<=.01:result["phase"]=certify(sol)
save();print(result)

