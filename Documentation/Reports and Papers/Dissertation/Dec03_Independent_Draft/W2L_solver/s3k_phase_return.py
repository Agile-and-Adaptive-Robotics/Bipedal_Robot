"""Hold the recovered s3k period and fourfold PF capacitance; solve the bilateral RG-to-F1 weight."""
import argparse,subprocess,sys,json
from pathlib import Path
import numpy as np
from solve_networks import read
p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results");a=p.parse_args()
tau=read(a.out/"s3k_recovered.json")["selected"]["2.4668"]["tau"]
hist=[];chosen=None
def run(gain,repeat=False):
    stem=f"s3k_tau{tau:.8f}_pf4.0000000"+(f"_gain{gain:.7f}" if gain!=1 else "")+"_drive4_24s"+("_repeat" if repeat else "")
    path=a.out/(stem+".json");cmd=[sys.executable,str(Path(__file__).with_name("solve_networks.py")),"s3k","--repo",str(a.repo),"--out",str(a.out),"--drive","4","--seconds","24","--tau",str(tau),"--pf-scale","4","--rg-pf-scale",str(gain)]
    if not path.exists() or repeat:subprocess.run(cmd+(["--repeat"] if repeat else []),check=True,timeout=60)
    t=read(path)["timing"];T=t["rg"]["period_s"];h=t["lock"]
    ok=T is not None and abs(T/2.4668-1)<=.01 and t["rg"]["cv"]<.1 and h["paired"]>=.75*h["cycles"] and h["resultant"]>.9
    d=dict(stem=stem,gain=gain,period=T,phase=h["phase"],eligible=ok);hist.append(d);return d
def check(d):
    if not (d["eligible"] and abs(d["phase"]-.1)<=.005):return
    r=run(d["gain"],True)
    with np.load(a.out/(d["stem"]+".npz")) as x,np.load(a.out/(r["stem"]+".npz")) as y:assert all(np.array_equal(x[k],y[k]) for k in x.files)
    return dict(**d,repeat_exact=True)
lo=run(.5);hi=run(1.);chosen=check(lo)
if chosen is None and lo["eligible"] and hi["eligible"] and (lo["phase"]-.1)*(hi["phase"]-.1)<=0:
    for k in range(5):
        g=round(lo["gain"]+(.1-lo["phase"])*(hi["gain"]-lo["gain"])/(hi["phase"]-lo["phase"]),7);d=run(g);chosen=check(d)
        if chosen or not d["eligible"]:break
        if (lo["phase"]-.1)*(d["phase"]-.1)<=0:hi=d
        else:lo=d
(a.out/"s3k_phase_final.json").write_text(json.dumps(dict(history=hist,selected=chosen),indent=2),encoding="utf-8");print(chosen)

