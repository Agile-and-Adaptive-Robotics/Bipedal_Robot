"""Recover the local native MN/Renshaw transfer and two syn6 weight rows from source."""
import argparse
import json
from pathlib import Path
import sys
from unittest.mock import patch
import xml.etree.ElementTree as ET
import numpy as np
from scipy.linalg import eigvals

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"))
parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results")
args=parser.parse_args()
spinal=args.repo/"Code/MuJoCo_SNS/spinal"
xml=args.repo/"Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer_Standalone.asim"
root=ET.parse(xml)
module=next(m for m in root.iter("NeuralModule") if m.findtext("ModuleName")=="IntegrateFireSim")
cells={n.findtext("Name"):n for n in module.iter("Neuron")}
types={n.findtext("ID"):n for n in module.findall("Synapses/NonSpikingSynapses/SynapseType")}
labels=["R Knee PF flx","R Knee MN flx","R Knee MN flx RE"]
pf,mn,rc=[cells[n] for n in labels]
def field(n,k):return float(n.findtext(k))
def edge(pre,post):
    matches=[row for row in module.iter("Connexion") if row.findtext("SourceID")==pre.findtext("ID") and row.findtext("TargetID")==post.findtext("ID")]
    row,=matches
    return [field(types[row.findtext("SynapseTypeID")],k) for k in ("SynAmp","ThreshV","SaturateV","Equil")]
p,q,r=edge(pf,mn),edge(mn,rc),edge(rc,mn)
def opening(u,edge):return np.clip((u-edge[1])/(edge[2]-edge[1]),0,1)
def conduct(u,edge):return edge[0]*opening(u,edge)
def k(edge,dest):return edge[0]*(edge[3]-dest)/(edge[2]-edge[1])
V2,V4=-55.,-50.
gm=1+conduct(V2,p)+conduct(V4,r)
V3=(field(mn,"RestingPot")+conduct(V2,p)*p[3]+conduct(V4,r)*r[3])/gm
assert field(mn,"Size")==field(rc,"Size")==1 and field(mn,"GMaxCa")==0
CM,CR=[field(n,"TimeConst")/1000 for n in (mn,rc)]
ca=field(rc,"GMaxCa");E=field(module,"CaEquilPot")
gate=[rc.find("CaActivation"),rc.find("CaDeactivation")]
slopes=np.array([field(n,"Slope") for n in gate])
def gates(v):
    z=np.array([1.,.5])*np.exp(-slopes*(v-np.array([field(n,"MidPoint") for n in gate])))
    inf=1/(1+z);tau=inf*np.sqrt(z)*np.array([field(n,"TimeConstant")/1000 for n in gate])
    return inf,tau
inf,tau=gates(V4)
balanced=-(field(rc,"RestingPot")-V4+conduct(V3,q)*(q[3]-V4)+ca*np.prod(inf)*(E-V4))
load=1+conduct(V3,q)+ca*np.prod(inf)
J=ca*inf[::-1]*(E-V4)
slope=slopes*inf*(1-inf)
def adm(s):return CR*s+load-sum(J*slope/(1+s*tau))
def symbolic(s):return k(p,V3)*adm(s)/((CM*s+gm)*adm(s)-k(r,V3)*k(q,V4))
def derivative(x,v):
    vm,vr,m,h=x
    return np.r_[(field(mn,"RestingPot")-vm+conduct(v,p)*(p[3]-vm)+conduct(vr,r)*(r[3]-vm))/CM,
                 (field(rc,"RestingPot")-vr+conduct(vm,q)*(q[3]-vr)+ca*m*h*(E-vr)+balanced)/CR,
                 (gates(vr)[0]-x[2:])/gates(vr)[1]]
x=np.r_[V3,V4,inf];delta=1e-5
np.testing.assert_allclose(derivative(x,V2),0,atol=1e-9)
A=np.column_stack([(derivative(x+delta*h,V2)-derivative(x-delta*h,V2))/(2*delta) for h in np.eye(4)])
B=(derivative(x,V2+delta)-derivative(x,V2-delta))/(2*delta)
for s in (0,2j*np.pi,20j,100j):
    np.testing.assert_allclose(symbolic(s),np.linalg.solve(s*np.eye(4)-A,B)[0],rtol=1e-7)
sys.path.insert(0,str(spinal/"fsa_design_20261101"))
import gait_dissertation_topology_audit as audit
from gait_topology_audit import raw
matrix={}
def capture(n):
    names=[node["name"] for node in n.net.populations]
    for dst in ("MN_semimem_r","MN_bifemsh_r"):
        matrix[dst]=[float(n.compiled.g_max_non[names.index(dst),names.index("PF_S"+str(j)+"_r")]) for j in range(1,7)]
    return raw(n)
with patch("gait_topology_audit.raw",capture):
    audit.audit("syn6","full")
doc=dict(labels=labels,edges=[p,q,r],V2=V2,V3=V3,V4=V4,holding_current=balanced,ca=ca,
         k32=k(p,V3),k43=k(q,V4),k34=k(r,V3),GM=gm,GR=load,tau=tau.tolist(),J_times_slope=(J*slope).tolist(),
         dc_open=k(p,V3)/gm,dc_closed=symbolic(0),poles=[[z.real,z.imag] for z in eigvals(A)],
         syn6_right_rows=matrix)
args.out.mkdir(parents=True,exist_ok=True)
(args.out/"motor_transfer.json").write_text(json.dumps(doc,indent=2))
print(json.dumps(doc,indent=2))

