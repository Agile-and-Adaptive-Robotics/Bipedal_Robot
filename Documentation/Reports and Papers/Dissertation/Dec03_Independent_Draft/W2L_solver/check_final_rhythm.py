"""Apply selected ground recruitment to the saved isolated neural experiment."""
import argparse
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch
import subprocess

base=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument("family",choices=("w2lvar","syn6","s3k"))
ap.add_argument("--solver",type=Path,default=base)
ap.add_argument("--ground",type=Path,default=base/"ground_tests")
ap.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"))
ap.add_argument("--pass-id",choices=("initial","repeat"))
a=ap.parse_args()
folder=a.ground/a.family
best=json.loads((folder/"refined.json").read_text())["best"]
meta=json.loads((folder/best/"metrics.json").read_text())
if a.pass_id:
    sys.path.insert(0,str(a.solver))
    import solve_networks as sol
    import numpy as np
    sp=a.repo/"Code/MuJoCo_SNS/spinal"
    sys.path[:0]=[str(sp),str(sp/"w2l_cpg"),str(sp/"fsa_design_20261101")]
    if a.family=="s3k":os.environ.pop("AARL_NET",None)
    else:os.environ["AARL_NET"]=a.family
    import build_network
    build=build_network.build
    def modified(*args,**kw):
        net=build(*args,**kw);c=net.compiled
        names=[p["name"] for p in net.net.populations]
        pre=np.array([n.startswith("PF_") for n in names])
        post=np.array([n.startswith("MN_") for n in names])
        ix=np.where(post[:,None]&pre[None,:]&(c.g_max_non>0)&(c.del_e>0))
        assert len(ix[0])==meta["positive_pf_mn_edges"]
        c.g_max_non[ix]*=meta["gain"]
        c.e_hi[ix]=c.e_lo[ix]+meta["width"]*(c.e_hi[ix]-c.e_lo[ix])
        c.e_lo[ix]+=meta.get("shift_mV",0.)
        c.e_hi[ix]+=meta.get("shift_mV",0.)
        return net
    with patch.object(build_network,"build",modified):
        result,t,signals=sol.gait(sp,a.family,"nominal",meta["tau"],24,meta["pf_C"],meta["rg_pf"],meta["drive"])
    dest=folder/("neural_"+a.pass_id)
    np.savez_compressed(dest.with_suffix(".npz"),t=t,**signals)
    dest.with_suffix(".json").write_text(json.dumps(result["timing"],indent=2))
    with (folder/"CHECKPOINT.md").open("a") as fp:fp.write(f"\n- Saved free-rhythm check {a.pass_id} at final ground recruitment.\n")
else:
    import numpy as np
    for step in ("initial","repeat"):
        if not (folder/("neural_"+step+".json")).exists():
            subprocess.run([sys.executable,*sys.argv,"--pass-id",step],timeout=60,check=True)
    with np.load(folder/"neural_initial.npz") as x,np.load(folder/"neural_repeat.npz") as y:
        exact=all(np.array_equal(x[k],y[k]) for k in x.files)
    fit=json.loads((folder/"neural_initial.json").read_text())
    period=fit["rg"]["period_s"];phase=fit["lock"]["phase"]
    passed=(period is not None and abs(period/2.4668-1)<=.01 and fit["rg"]["cv"]<.1 and
            fit["lock"]["paired"]>=.75*fit["lock"]["cycles"] and fit["lock"]["resultant"]>.9 and abs(phase-.1)<=.005)
    check=dict(exact=exact,period=period,phase=phase,passed=passed)
    (folder/"neural_check.json").write_text(json.dumps(check,indent=2))
    with (folder/"CHECKPOINT.md").open("a") as fp:fp.write(f"\n- Verified final isolated rhythm: {check}\n")
    print(check)

