"""Generate the tutorial figures from saved traces and local transfer matrices."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.signal import StateSpace, step
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
p=argparse.ArgumentParser();p.add_argument("--results",type=Path,default=Path(__file__).parent/"results");p.add_argument("--out",type=Path,default=Path(__file__).parent/"report_source");args=p.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
def read(stem):return json.loads((args.results/(stem+".json")).read_text())
def save(fig,name):
    fig.savefig(args.out/name,bbox_inches="tight",pad_inches=.06);plt.close(fig)
plt.rcParams.update({"font.size":9.3,"axes.labelsize":9,"axes.spines.right":False,"axes.spines.top":False,"pdf.fonttype":42,"font.family":"DejaVu Sans","axes.titlelocation":"left"})
colors=["#195c73","#b35420","#4d6552","#704987"]; styles=["-","--",":","-."]
r=read("W2L_nominal")
fig,ax=plt.subplots(figsize=(6.65,1.76),layout="constrained")
with np.load(args.results/"W2L_nominal.npz") as d:
    t=d["t"];select=(t>=2.15)&(t<=4.60)
    for key,label,ls,col in zip(["rg","pf","mn"],["Flexor RG","Knee flexor PF","Knee flexor MN"],styles,colors):
        ax.plot(t[select],d[key][select],ls,color=col,label=label,lw=1.35)
        ev=np.array(r["timing"][key]["onsets_s"]);ev=ev[(ev>=2.15)&(ev<=4.60)]
        ax.scatter(ev,np.interp(ev,t,d[key]),s=12,color=col,zorder=3)
ax.set(xlabel="Time in the supported ground trial (s)",ylabel="Membrane potential (mV)")
ax.legend(loc="upper center",bbox_to_anchor=(.5,1.28),ncol=3,frameon=False)
save(fig,"native_trace.pdf")
fig,ax=plt.subplots(figsize=(6.6,1.94),layout="constrained")
for name,col,ls,label in zip(["W2L","w2lvar","s3k","syn6"],colors,styles,["Native W2L","W2Lvar","s3k","syn6"]):
    data=read(name+"_nominal")["local"];A=np.array(data["A"]);B=np.array(data["B"]);C=np.eye(len(A))[1]
    t,y=step(StateSpace(A,B[:,None],C[None,:],0),T=np.linspace(0,.55,551))
    ax.plot(t*1000,y/data["dc_gain"],ls,color=col,label=label,lw=1.5)
ax.axhline(1,color=".45",lw=.6);ax.set(xlabel="Time after a small RG voltage step (ms)",ylabel="MN change / final change")
ax.legend(ncol=4,frameon=False,loc="upper center",bbox_to_anchor=(.5,1.24))
save(fig,"response.pdf")
f,axs=plt.subplots(3,2,figsize=(6.55,3.6),sharex="col",layout="constrained")
for i,(fam,label) in enumerate([("w2lvar","W2Lvar"),("s3k","s3k"),("syn6","syn6")]):
    for j,stem in enumerate([fam+"_nominal_24s",read("verified_solutions")[fam]["stem"]]):
        ax=axs[i,j]
        with np.load(args.results/(stem+".npz")) as d:
            t=d["t"]
            if j:
                timing=read(stem)["timing"];start,end=timing["rg"]["onsets_s"][2:4]
                x=(t-start)/(end-start);sel=(x>=-.025)&(x<=1.015)
                ev=next(v for v in timing["pf"]["onsets_s"] if start<=v<end)
                ax.axvline(.1,color=".48",lw=.75);ax.scatter((ev-start)/(end-start),np.interp(ev,t,d["pf"]),s=18,color=colors[1],zorder=4)
            else:
                x=t;sel=(t>=2)&(t<=16)
            for k,ls,col in zip(["rg","pf"],styles,colors):
                ax.plot(x[sel],d[k][sel],ls,color=col,lw=1.1)
            if not j:ax.set_ylabel(f"{label}\n(mV)")
            ax.grid(axis="x",alpha=.16)
axs[0,0].set_title("A   Original inputs and parameters",fontsize=10)
axs[0,1].set_title("B   Fitted neural cycle",fontsize=10)
axs[-1,0].set_xlabel("Time (s)");axs[-1,1].set_xlabel("Phase from right flexor RG onset")
handles=[Line2D([],[],color=colors[0],ls="-",label="Right flexor RG"),Line2D([],[],color=colors[1],ls="--",label="Selected PF"),Line2D([],[],ls="",marker="o",color=colors[1],label="PF onset"),Line2D([],[],marker="|",ls="",color=".4",markersize=10,label="Target phase")]
f.legend(handles=handles,loc="outside lower center",ncol=4,fontsize=8,frameon=False)
save(f,"rhythms.pdf")

