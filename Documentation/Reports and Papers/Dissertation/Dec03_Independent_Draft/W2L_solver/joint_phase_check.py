"""Combine the two previously evaluated W2Lvar adjustments and verify if accepted."""
from pathlib import Path
import argparse,sys,subprocess,json
import numpy as np
from solve_networks import read
p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results")
a=p.parse_args();f="w2lvar";tau=read(a.out/"w2lvar_fit.json")[1]["selected"][0]
cap=read(a.out/"w2lvar_phase.json")["history"][-1]["scale"]
gain=read(a.out/"w2lvar_phase_gain.json")["history"][-1]["scale"]
cmd=[sys.executable,str(Path(__file__).with_name("solve_networks.py")),f,"--repo",str(a.repo),"--out",str(a.out),"--tau",str(tau),"--seconds","24","--pf-scale",str(cap),"--rg-pf-scale",str(gain)]
stem=f"{f}_tau{tau:.8f}_pf{cap:.7f}_gain{gain:.7f}_24s"
subprocess.run(cmd,check=True,timeout=60);t=read(a.out/(stem+".json"))["timing"];h=t["lock"]
valid=t["rg"]["period_s"] is not None and t["rg"]["cv"]<.10 and h["paired"]>=.75*h["cycles"] and h["resultant"]>.9 and abs(t["rg"]["period_s"]/2.4668-1)<=.01 and abs(h["phase"]-.10)<=.005
exact=None
if valid:
    subprocess.run(cmd+["--repeat"],check=True,timeout=60)
    with np.load(a.out/(stem+".npz")) as x,np.load(a.out/(stem+"_repeat.npz")) as y:
        exact=all(np.array_equal(x[k],y[k]) for k in x.files)
    assert exact
record=dict(stem=stem,period=t["rg"]["period_s"],phase=h["phase"],pass_both=valid,repeat_exact=exact)
(a.out/"w2lvar_joint_phase.json").write_text(json.dumps(record,indent=2),encoding="utf-8");print(record)

