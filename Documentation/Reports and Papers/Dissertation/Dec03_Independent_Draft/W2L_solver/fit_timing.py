"""Use 24 s timing runs from solve_networks, then refine using bracketed interpolation.
Run --family once per model. Keeps every new JSON and trace; verifies a selected fit in a new process.
"""
import argparse,json,subprocess,sys
from pathlib import Path
import numpy as np
from solve_networks import read
def fit(family,root,out):
    target_stride=1.2334
    targets=[target_stride,2*target_stride]
    def run(tau=None,repeat=False):
        label="nominal" if tau is None else f"tau{tau:.8f}"
        stem=f"{family}_{label}_24s"+("_repeat" if repeat else "")
        path=out/(stem+".json")
        if repeat or not path.exists():
            cmd=[sys.executable,str(Path(__file__).with_name("solve_networks.py")),family,"--seconds","24","--repo",str(root),"--out",str(out)]
            if tau is not None:cmd.extend(["--tau",f"{tau:.8f}"])
            if repeat:cmd.append("--repeat")
            subprocess.run(cmd,check=True,timeout=60)
        d=read(path); t=d["timing"]
        ok=t["rg"]["period_s"] is not None and t["rg"]["cv"]<.1 and t["lock"]["paired"]>=.75*t["lock"]["cycles"] and t["lock"]["resultant"]>.90
        return (d["rg_tau_s"],t["rg"]["period_s"] if ok else None,stem)
    endpoints=[run(.15),run()]
    trials=[]
    for target in targets:
        left,right=endpoints
        row={"target_s":target,"endpoints":endpoints,"attempts":[],"selected":None}
        if any(q[1] is None for q in endpoints) or (left[1]-target)*(right[1]-target)>0:
            row["reason"]="No eligible sign-changing bracket at tested endpoints"
        else:
            for _ in range(6):
                tau=left[0]+(target-left[1])*(right[0]-left[0])/(right[1]-left[1])
                current=run(round(tau,8));row["attempts"].append(current)
                if current[1] is None:break
                if abs(current[1]/target-1)<=.01:
                    repeated=run(current[0],True)
                    with np.load(out/(current[2]+".npz")) as a,np.load(out/(repeated[2]+".npz")) as b:
                        exact=all(np.array_equal(a[k],b[k]) for k in a.files)
                    assert exact and current[:2]==repeated[:2]
                    row["selected"]=current;row["repeat_exact"]=bool(exact);break
                if (left[1]-target)*(current[1]-target)<=0:right=current
                else:left=current
        trials.append(row)
        (out/(family+"_fit.json")).write_text(json.dumps(trials,indent=2),encoding="utf-8")
    print(family,trials)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("family",choices=["s3k","w2lvar","syn6"])
    p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results")
    a=p.parse_args();fit(a.family,a.repo,a.out)

