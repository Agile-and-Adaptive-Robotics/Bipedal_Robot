"""Make the two voltage/response figures from the checkpointed data."""
from pathlib import Path
import json
import numpy as np
from scipy.signal import StateSpace,step
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
base=Path(__file__).resolve().parent;results=base/"results"
read=lambda name:json.loads((results/name).read_text())
plt.rcParams.update({"font.size":9,"axes.spines.right":False,"axes.spines.top":False,"font.family":"DejaVu Sans","pdf.fonttype":42})
colors=["#195c73","#b4531e","#4e6451"]
styles=["-","--",":"]
fig,ax=plt.subplots(1,2,figsize=(7.1,2.48),constrained_layout=True)
d=read("W2L_nominal.json")
with np.load(results/"W2L_nominal.npz") as z:
    for i,(k,n) in enumerate([("rg","RG"),("pf","Knee PF"),("mn","Knee MN")]):
        t=z["t"];p=(t>=2.15)&(t<=4.5);ax[0].plot(t[p],z[k][p],styles[i],color=colors[i],label=n)
        for ev in d["timing"][k]["onsets_s"][:2]:
            ax[0].plot(ev,np.interp(ev,t,z[k]),"o",color=colors[i],ms=3)
ax[0].set(xlabel="Trial time (s)",ylabel="Membrane voltage (mV)",title="A   W2L right knee, saved ground trial")
ax[0].legend(fontsize=7,ncol=3,frameon=False,loc="upper center",bbox_to_anchor=(.5,-.26),handlelength=1.4,columnspacing=.6)
for name,style,color in [("W2L","-",colors[0]),("w2lvar","--",colors[1]),("s3k",":",colors[2]),("syn6","-.",'#69477e')]:
    l=read(name+"_nominal.json")["local"];A=np.array(l["A"]);B=np.array(l["B"])[:,None]
    C=np.zeros((1,len(A)));C[0,1]=1
    t,y=step(StateSpace(A,B,C,0),T=np.linspace(0,.55,551))
    ax[1].plot(t*1000,y/l["dc_gain"],style,color=color,label=name if name!="w2lvar" else "W2Lvar")
ax[1].axhline(1,color="#777777",lw=.5);ax[1].set(xlabel="Time after small voltage step (ms)",ylabel="Fraction of final MN change",title="B   Isolated RG-to-MN pathways")
ax[1].legend(fontsize=7,ncol=2,frameon=False,loc="lower right")
fig.savefig(base/"response.pdf");plt.close(fig)
fig,ax=plt.subplots(3,2,figsize=(7.05,3.2),sharex="col",constrained_layout=True)
final=read("verified_solutions.json")
for i,(name,title) in enumerate([("w2lvar","W2Lvar"),("s3k","s3k"),("syn6","syn6")]):
    for j,zname in enumerate([name+"_nominal_24s",final[name]["stem"]]):
        a=ax[i,j]
        with np.load(results/(zname+".npz")) as z:
            t=z["t"]
            if j:
                events=read(zname+".json")["timing"]["rg"]["onsets_s"];start,end=events[2:4]
                tx=(t-start)/(end-start);sel=(tx>=-.03)&(tx<=1.02);a.axvline(.10,color="#999999",lw=.65)
            else:
                tx=t;sel=(t>=2)&(t<=16)
            for k,ls,col in zip(["rg","pf"],styles,colors):
                a.plot(tx[sel],z[k][sel],ls,color=col,lw=1.,label="RG" if k=="rg" else "PF")
            if j:
                ev=read(zname+".json")["timing"]["pf"]["onsets_s"];e=next(x for x in ev if start<=x<end)
                a.plot((e-start)/(end-start),np.interp(e,t,z["pf"]),"o",color=colors[1],ms=3)
            if not j:a.set_ylabel(title+"\\n(mV)")
            a.grid(axis="x",alpha=.18)
ax[0,0].set_title("Saved drive and parameters",fontsize=10)
ax[0,1].set_title("Final fit, one right RG cycle",fontsize=10)
ax[0,0].legend(ncol=2,fontsize=6.5,frameon=True,loc="upper right")
ax[-1,0].set_xlabel("Time (s)");ax[-1,1].set_xlabel("Phase from right flexor RG onset")
fig.savefig(base/"rhythms.pdf");plt.close(fig)
