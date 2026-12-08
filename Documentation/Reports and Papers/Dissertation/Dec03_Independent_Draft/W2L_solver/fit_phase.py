"""Place PF onset at 0.10 cycle while holding the previously selected intrinsic period."""
import argparse,subprocess,sys,json
from pathlib import Path
import numpy as np
from solve_networks import read
def fit(family,root,out,gain=False):
    fit=read(out/(family+"_fit.json"))[1]
    tau=fit["selected"][0];T=fit["target_s"];goal=.10
    history=[];tag="gain" if gain else "pf"; option="--rg-pf-scale" if gain else "--pf-scale"
    def run(scale,repeat=False):
        label=f"{family}_tau{tau:.8f}"+(f"_{tag}{scale:.7f}" if scale!=1. else "")+"_24s"+("_repeat" if repeat else "")
        path=out/(label+".json")
        if repeat or not path.exists():
            cmd=[sys.executable,str(Path(__file__).with_name("solve_networks.py")),family,"--repo",str(root),"--out",str(out),"--tau",str(tau),option,str(scale),"--seconds","24"]
            if repeat:cmd.append("--repeat")
            subprocess.run(cmd,check=True,timeout=60)
        t=read(path)["timing"];lock=t["lock"];phase=lock["phase"]
        valid=t["rg"]["period_s"] is not None and t["rg"]["cv"]<.10 and lock["paired"]>=.75*lock["cycles"] and lock["resultant"]>.90 and abs(t["rg"]["period_s"]/T-1)<=.01
        history.append(dict(scale=scale,phase=phase,period=t["rg"]["period_s"],valid=valid,stem=label))
        return phase if valid else None
    initial=run(1.)
    end=(2. if initial>goal else .5) if gain else (.25 if initial>goal else 4.)
    other=run(end);selected=None
    if other is not None and (initial-goal)*(other-goal)<=0:
        x0,y0,x1,y1=1.,initial,end,other
        for _ in range(5):
            x=round(x0+(goal-y0)*(x1-x0)/(y1-y0),7);y=run(x)
            if y is None:break
            if abs(y-goal)<=.005:
                first=history[-1].copy();run(x,True)
                with np.load(out/(first["stem"]+".npz")) as a,np.load(out/(history[-1]["stem"]+".npz")) as b:
                    equal=all(np.array_equal(a[k],b[k]) for k in a.files)
                assert equal
                selected=dict(**first,repeat_exact=equal);break
            if (y0-goal)*(y-goal)<=0:x1,y1=x,y
            else:x0,y0=x,y
    record=dict(target_phase=goal,tolerance=.005,target_period_s=T,knob=option,bounds=[.5,2.] if gain else [.25,4.],history=history,selected=selected)
    (out/(family+("_phase_gain.json" if gain else "_phase.json"))).write_text(json.dumps(record,indent=2),encoding="utf-8");print(family,record)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("family",choices=["w2lvar","syn6"]);p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"))
    p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results");p.add_argument("--gain",action="store_true");a=p.parse_args();fit(a.family,a.repo,a.out,a.gain)

