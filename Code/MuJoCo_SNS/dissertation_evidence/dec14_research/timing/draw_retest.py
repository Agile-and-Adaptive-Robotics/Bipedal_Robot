"""Draw Figure 6.5 as native vector artwork. Python with matplotlib and Arial."""
import csv
from pathlib import Path
from math import hypot
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, PathPatch
from matplotlib.path import Path as MPath
D=Path(__file__).resolve().parent
stem=D/"controller_retest_and_optimization"
source=D.parent/"netdata"/"w2l.csv"
if source.exists():
    with open(source,encoding="utf-8-sig") as f:
        syn={(r["source"],r["destination"]):r for r in csv.DictReader(f)}
    for side in ("ext","flx"):
        for pre in ("PF "+side,side+" Ib"):
            item=syn["L Knee "+pre,"L Knee MN "+side]
            assert item["sign"]=="exc" and float(item["conductance_uS"])>0
mpl.rcParams.update({"font.family":"Arial","font.size":10.7,"pdf.fonttype":42,"svg.fonttype":"none"})
W,H=418,302
f=plt.figure(figsize=(W/72,H/72),dpi=144)
ax=f.add_axes([0,0,1,1]);ax.set_xlim(0,W);ax.set_ylim(H,0);ax.axis('off')
ink="#142f40"; edge="#445866"; exc="#006faa"; ret="#006f63"; muscle="#9b452d"
def txt(x,y,s,weight="regular",color=ink,size=10.7,ha="center"):
    return ax.text(x,y,s,ha=ha,va="center",fontweight=weight,color=color,fontsize=size,linespacing=1.12)
def box(x,y,w,h,s,c="#edf3f5",e=edge,weight="regular",radius=3):
    ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle=f"round,pad=0,rounding_size={radius}",facecolor=c,edgecolor=e,lw=.85))
    txt(x,y,s,weight)
def arrow(*p,c=edge,open_=False):
    x,y=p[-1];a,b=p[-2]
    d=hypot(x-a,y-b); u=(x-a)/d;v=(y-b)/d
    r=6.7 if open_ else 6; w=3.3 if open_ else 2.7
    bx=x-r*u;by=y-r*v
    xx,yy=zip(*(p[:-1]+((bx,by),)))
    ax.plot(xx,yy,color=c,lw=1.4,solid_capstyle="butt",solid_joinstyle="round")
    ax.add_patch(Polygon([(x,y),(bx-v*w,by+u*w),(bx+v*w,by-u*w)],closed=True,fc="white" if open_ else c,ec=c,lw=1.2))
def mus(x,y):
    ax.plot([x-41,x+41],[y,y],lw=3,c="#bd9581")
    def line(k):
        return [(x-32,y),(x-22,y),(x-16,y-k),(x,y-k),(x+16,y-k),(x+22,y),(x+32,y)]
    curve=[1]+[4]*6
    ax.add_patch(PathPatch(MPath(line(9)+line(-9)[-2::-1],[1]+[4]*12),fc="#e6a180",ec=muscle,lw=1))
    for k in (-5,0,5):
        ax.add_patch(PathPatch(MPath(line(k),curve),fc="none",ec=muscle,lw=.7))
txt(1,9,"(A)   Left knee pathways in W2L", "bold",size=12.2,ha="left")
arrow((206,9),(223,9),c=exc,open_=True);txt(229,9,"Excitatory synapse",ha="left")
arrow((326,9),(343,9));txt(349,9,"Signal",ha="left")
box(383,93,66,77,"Knee\njoint",c="#f4f2ee")
for sign,label in ((-1,"Extensor"),(1,"Flexor")):
    y=93+sign*22;z=93+sign*58
    box(41,y,78,21,label+" PF",c="#eaf4fc",e=exc)
    box(155,y,82,21,label+" MN",c="#cce6f6",e=exc,weight="bold")
    box(155,z,82,19,label+" Ib",c="#ebf7f2",e=ret,radius=9)
    arrow((80,y),(113,y),c=exc,open_=True)
    arrow((155,z-sign*9.5),(155,y+sign*11.5),c=exc,open_=True)
    arrow((196,y),(224,y))
    mus(266,y)
    txt(266,y-sign*15,label.lower()+" muscle",size=10.3)
    arrow((266,y+sign*9),(266,z),(197,z),c=ret)
    txt(225,z-sign*8,"Force",color=ret,size=10.3)
    arrow((307,y),(349,y))
    txt(328,y+sign*9,"Torque",size=10.3)
txt(1,177,"Proposed retest after moving an actuator attachment",weight="bold",size=11.3,ha="left")
def sequence(y,strings):
    for (x,w),s in zip([(61,118),(203,122),(351,130)],strings):
        box(x,y,w,37,s,"#f5f8fa",e="#70838c",radius=2)
    for a,b in ((120,141),(264,285)):
        arrow((a,y),(b,y))
sequence(206,["Revise the\nattachment in CAD","Update the path\nin MuJoCo","Repeat the trial\nthrough Simulink"])
ax.plot([1,417],[235,235],c="#9caeb6",lw=.75)
txt(1,249,"(B)   Staged controller optimization", "bold",size=12.2,ha="left")
sequence(281,["Set the target and\nparameter bounds","Simulate and score\neach candidate","Retest the best\nsettings independently"])
f.savefig(stem.with_suffix(".pdf"),metadata={"Title":"W2L knee pathways, geometry retest, and staged optimization","CreationDate":None})
f.savefig(stem.with_suffix(".png"),dpi=240)
stem.with_name(stem.name+"_alt.txt").write_text(
"Panel A. In the left knee of the Walker Two-Layer controller, each pattern formation neuron excites its corresponding extensor or flexor motor neuron. The motor neuron activates a muscle that produces knee torque. Muscle force returns through a group Ib neuron that excites the same motor neuron. The proposed retest revises an attachment in CAD, updates the route in MuJoCo, and repeats the trial through Simulink. Panel B. For each stage, set the target and parameter bounds, simulate and score candidates, and retest the best settings independently.\n",encoding="utf-8")
