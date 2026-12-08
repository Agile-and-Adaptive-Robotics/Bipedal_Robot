"""Score saved physical loading intervals and plot bilateral knee motion against the reference."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument("--spinal",type=Path,default=Path("D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal"))
ap.add_argument("--ground",type=Path,default=root/"ground_tests")
ap.add_argument("--figure-dir",type=Path,default=root/"report_source")
args=ap.parse_args();sys.path.insert(0,str(args.spinal))
import kine_ref
def read(p):return json.loads(p.read_text())
summary={}
ref=kine_ref.ref_cached()
fig,axes=plt.subplots(3,2,figsize=(6.65,3.55),sharex=True,sharey=True,layout="constrained")
for row,f in enumerate(("w2lvar","s3k","syn6")):
    d=args.ground/f;selection=read(d/"refined.json");case=selection["best"]
    a=read(d/"timing"/"metrics.json");b=read(d/case/"metrics.json")
    with np.load(d/case/"recording.npz") as rec:
        t=rec["t"];names=rec["key_joints"].tolist()
        for col,side in enumerate(("r","l")):
            leg=b["legs"][side];refcurve=ref[side]["knee"]
            q=rec["q"][:,names.index("knee_angle_"+side)]
            curves=[]
            for start,stop in zip(leg["onsets"],leg["onsets"][1:]):
                if .35<=stop-start<=2.5:
                    curves.append(np.interp(start+(stop-start)*kine_ref.GRID/100,t,q))
            assert len(curves)==leg["n"]
            mean=np.mean(curves,axis=0)
            leg["knee_rmse_deg"]=float(np.sqrt(np.mean((mean-refcurve)**2)))
            ax=axes[row,col]
            ax.plot(kine_ref.GRID,refcurve,"--",c="#333333",lw=1.5)
            ax.plot(kine_ref.GRID,mean,c="#126a7b",lw=1.75)
            ax.axhline(0,c=".7",lw=.5);ax.spines[["top","right"]].set_visible(False)
            if not row: ax.set_title(["Right knee","Left knee"][col],fontsize=10)
            if not col: ax.set_ylabel(["W2Lvar","s3k","syn6"][row]+"\n(deg)",fontsize=9)
            if row==2: ax.set_xlabel("Loading interval (%)",fontsize=9)
            ax.tick_params(labelsize=8)
    summary[f]=dict(baseline=a,selected=b,case=case,repeat=selection["exact"][case],
                    timing_repeat=read(d/"selection.json")["exact"]["timing"],neural=read(d/"neural_check.json"))
fig.legend(handles=[Line2D([],[],linestyle="--",color="#333333",label="Measured reference"),
                    Line2D([],[],color="#126a7b",label="Supported simulation, mean")],
           loc="outside lower center" if matplotlib.__version__.split(".")[:2]>=["3","7"] else "lower center",
           ncol=2,frameon=False,fontsize=9)
args.figure_dir.mkdir(exist_ok=True,parents=True)
fig.savefig(args.figure_dir/"ground_knees.pdf",bbox_inches="tight",pad_inches=.05)
(args.ground/"ground_summary.json").write_text(json.dumps(summary,indent=2))
for f,k in summary.items():
    b=k["selected"];print(f,k["case"],k["repeat"],k["neural"],
          [(s,b["legs"][s]["n"],b["legs"][s]["T"],b["legs"][s]["duty"],b["legs"][s]["knee_rmse_deg"]) for s in ("r","l")],b["ds"])

