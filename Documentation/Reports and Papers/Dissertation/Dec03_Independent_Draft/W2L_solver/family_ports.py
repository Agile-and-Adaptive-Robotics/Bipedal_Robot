"""Full Gait2392 two-port calculation using the compiled synapses and active sodium gates."""
import argparse
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

root=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("family",choices=("w2lvar","s3k","syn6"))
p.add_argument("--ground",type=Path,default=root/"ground_tests")
p.add_argument("--out",type=Path,default=root/"results")
p.add_argument("--spinal",type=Path,default=Path("D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal"))
a=p.parse_args();family=a.family
sys.path.insert(0,str(a.spinal/"fsa_design_20261101"))
import gait_dissertation_topology_audit as recon
from gait_topology_audit import raw
nets=[]
def capture(net):
    nets.append(net)
    return raw(net)
with patch("gait_topology_audit.raw",capture):recon.audit(family,"full")
net=nets[0];c=net.compiled
names=[node["name"] for node in net.net.populations]
d=a.ground/family;case=json.loads((d/"refined.json").read_text())["best"]
meta=json.loads((d/case/"metrics.json").read_text())
pf={"s3k":"PF_F1_","syn6":"PF_S4_","w2lvar":"PF_KNEE-F_"}[family]
assert not c.spiking and not c.electrical and not c.electrical_rectified
n=len(names)
layer,j=np.nonzero(c.g_ion)
assert len(j)==4 and len(set(j))==4
assert np.all(c.pow_a[layer,j]==1) and np.all(c.pow_b[layer,j]==1) and np.all(c.pow_c[layer,j]==0)
c.tau_max_b[layer,j]=meta["tau"]
for side in ("r","l"):
    k=names.index(pf+side)
    c.c_m[k]*=meta["pf_C"]
    c.g_max_non[k,names.index("RG_F_"+side)]*=meta["rg_pf"]
post,pre=np.where(c.g_max_non>0)
g=c.g_max_non[post,pre].copy();lo=c.e_lo[post,pre].copy();hi=c.e_hi[post,pre].copy();E=c.del_e[post,pre]
recruit=np.array([names[i].startswith("MN_") and names[k].startswith("PF_") for i,k in zip(post,pre)]) & (E>0)
assert recruit.sum()==meta["positive_pf_mn_edges"]
g[recruit]*=meta["gain"];hi[recruit]=lo[recruit]+meta["width"]*(hi[recruit]-lo[recruit])
lo[recruit]+=meta.get("shift_mV",0);hi[recruit]+=meta.get("shift_mV",0)
v=np.full(n,2.45);S=np.clip((v[pre]-lo)/(hi-lo),0,1)
assert not np.any((v[pre]==lo)|(v[pre]==hi))
def inf(gate,u):
    k=getattr(c,"k_"+gate)[layer,j]
    slope=getattr(c,"slope_"+gate)[layer,j]
    e=getattr(c,"e_"+gate)[layer,j]
    return 1/(1+k*np.exp(slope*(e-u[j])))
af=inf("a",v);bf=inf("b",v)
gi=c.g_ion[layer,j];drive=c.e_ion[layer,j]-v[j]
def residual(x):
    u=x[:n];b=x[n:];I=c.g_m*(c.V_rest-u)+c.i_b
    np.add.at(I,post,g*np.clip((u[pre]-lo)/(hi-lo),0,1)*(E-u[post]))
    I[j]+=gi*inf("a",u)*b*(c.e_ion[layer,j]-u[j])
    return np.r_[I,inf("b",u)-b]
K=np.diag(np.r_[c.g_m,np.ones(len(j))])
np.add.at(K,(post,post),g*S)
np.add.at(K,(post,pre),-g*(E-v[post])/(hi-lo)*((S>0)&(S<1)))
a_slope=c.slope_a[layer,j]*af*(1-af)
K[j,j]+=gi*bf*(af-a_slope*drive)
idx=n+np.arange(len(j))
K[j,idx]=-gi*af*drive
K[idx,j]=-c.slope_b[layer,j]*bf*(1-bf)
mass=np.r_[c.c_m,c.tau_max_b[layer,j]]
x=np.r_[v,bf];hold=-residual(x)[:n]
# Directional difference checks all rows with independently evaluated currents.
for seed in range(3):
    vtest=np.random.default_rng(seed).normal(size=len(x));eps=1e-6
    np.testing.assert_allclose((residual(x+eps*vtest)-residual(x-eps*vtest))/(2*eps),-K@vtest,rtol=1e-7,atol=3e-7)
ports=[names.index("RG_F_r"),names.index("MN_bifemsh_r")]
Q=np.eye(len(x))[:,ports];solve=splu(csc_matrix(K)).solve
X=solve(Q);z=Q.T@X
zp=-Q.T@solve(mass[:,None]*X)
R=z[1,1];C=-zp[1,1]/R**2
f=1.;s=2j*np.pi*f;Y=K+s*np.diag(mass);internal=np.setdiff1d(np.arange(len(x)),ports)
Z=np.linalg.inv(Y[np.ix_(ports,ports)]-Y[np.ix_(ports,internal)]@
    splu(csc_matrix(Y[np.ix_(internal,internal)])).solve(Y[np.ix_(internal,ports)]))
np.testing.assert_allclose(Z,Q.T@splu(csc_matrix(Y)).solve(Q.astype(complex)),atol=1e-9)
poles=np.linalg.eigvals(-K/mass[:,None])
out=dict(family=family,setting=case,cells=n,states=len(x),sloping_edges=int(((S>0)&(S<1)).sum()),
         R_Mohm=R,C_nF=1000*C,tau_ms=1000*R*C,dc_trans=z[1,0],dc_voltage_gain=z[1,0]/z[0,0],
         complex_error_1Hz=float(abs(R/(1+s*R*C)-Z[1,1])/abs(Z[1,1])),max_real_pole=poles.real.max(),
         unstable_modes=int((poles.real>0).sum()),holding_nA=hold.tolist(),names=names)
a.out.mkdir(exist_ok=True,parents=True)
(a.out/(family+"_ports.json")).write_text(json.dumps(out,indent=2))
print({k:v for k,v in out.items() if k not in ("names","holding_nA")})

