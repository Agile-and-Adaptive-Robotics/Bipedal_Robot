"""Reproduce the source-specific examples. Run one family per fresh myo interpreter.
Example: python solve_networks.py s3k --trial nominal --repo D:/GitHub/Bipedal_Robot
Trials: low, nominal, high; use --repeat for independent verification at a chosen setting.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch
import xml.etree.ElementTree as ET

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["CONDA_PREFIX"] = str(Path(sys.executable).parent)
import numpy as np
from scipy.linalg import eigvals
from scipy.signal import ss2tf

def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def local_solution(cell, edge, cal=None):
    """Two source edges. Hold the upstream voltage and balance PF with constant current."""
    p, n = cell
    a, b = edge
    upstream = (a[1]+a[2])/2
    vp = (b[1]+b[2])/2
    vm = (n["leak"]*n["rest"]+n["bias"]+.5*b[0]*b[3])/(n["leak"]+.5*b[0])
    def fraction(v,e):
        return np.clip((v-e[1])/(e[2]-e[1]),0.,1.)
    def gates(v):
        z=np.array([np.exp(-cal["sm"]*(v-cal["vm"])), .5*np.exp(-cal["sh"]*(v-cal["vh"]))])
        inf=1/(1+z)
        return inf,inf*np.sqrt(z)*np.array([cal["tm"],cal["th"]])
    gates0=gates(vp)[0] if cal else np.array([])
    ion=(cal["g"]*np.prod(gates0)*(cal["E"]-vp)) if cal else 0.
    clamp=p["leak"]*(vp-p["rest"])-p["bias"]-.5*a[0]*(a[3]-vp)-ion
    x=np.array([vp,vm,*gates0])
    def rhs(x,u):
        v,mn=x[:2]
        ip=p["bias"]+clamp+p["leak"]*(p["rest"]-v)+a[0]*fraction(u,a)*(a[3]-v)
        im=n["bias"]+n["leak"]*(n["rest"]-mn)+b[0]*fraction(v,b)*(b[3]-mn)
        if cal:
            target,tau=gates(v)
            ip+=cal["g"]*x[2]*x[3]*(cal["E"]-v)
            return np.r_[ip/p["C"],im/n["C"],(target-x[2:])/tau]
        return np.array([ip/p["C"],im/n["C"]])
    A=np.zeros((len(x),len(x)))
    A[0,0]=-(p["leak"]+.5*a[0]+(cal["g"]*np.prod(gates0) if cal else 0))/p["C"]
    A[1,1]=-(n["leak"]+.5*b[0])/n["C"]
    A[1,0]=b[0]*(b[3]-vm)/((b[2]-b[1])*n["C"])
    if cal:
        inf,tau=gates(vp)
        for j,slope in enumerate([cal["sm"],cal["sh"]]):
            A[2+j,0]=slope*inf[j]*(1-inf[j])/tau[j]
            A[2+j,2+j]=-1/tau[j]
            A[0,2+j]=cal["g"]*inf[1-j]*(cal["E"]-vp)/p["C"]
    B=np.zeros(len(x));B[0]=a[0]*(a[3]-vp)/((a[2]-a[1])*p["C"])
    C=np.zeros(len(x));C[1]=1.
    eps=1e-5
    J=np.column_stack([(rhs(x+eps*h,upstream)-rhs(x-eps*h,upstream))/(2*eps) for h in np.eye(len(x))])
    np.testing.assert_allclose(J,A,rtol=1e-7,atol=2e-7)
    np.testing.assert_allclose((rhs(x,upstream+eps)-rhs(x,upstream-eps))/(2*eps),B,rtol=1e-7,atol=1e-8)
    assert np.max(np.abs(rhs(x,upstream)))<1e-8
    num,den=ss2tf(A,B[:,None],C[None,:],0.);num=num[0];num[abs(num)<1e-8*max(abs(num))]=0
    def transfer(s):
        return C@np.linalg.solve(s*np.eye(len(x))-A,B)
    H0=float(transfer(0));poles=eigvals(A);stable=bool(np.all(poles.real<0))
    moment=float(C@np.linalg.solve(A,np.linalg.solve(A,B))/H0) if H0 and stable else None
    return dict(source_edges=edge,cells=cell,calcium=cal,upstream_mV=upstream,state=x.tolist(),PF_holding_current=clamp,
                A=A.tolist(),B=B.tolist(),numerator=num.tolist(),denominator=den.tolist(),
                poles=[[v.real,v.imag] for v in poles],Hurwitz=stable,dc_gain=H0,first_moment_s=moment,
                magnitude_1Hz=abs(transfer(2j*np.pi)),phase_1Hz_deg=np.angle(transfer(2j*np.pi),deg=True),
                max_jacobian_error=float(np.max(abs(A-J))))

def crossings(t,v):
    lo=float(np.min(v));hi=float(np.max(v));amp=hi-lo
    out=[];ready=False;candidate=None
    if amp>=0.25:
        for k in range(1,len(t)):
            if v[k]<=lo+.35*amp:
                ready=True;candidate=None
            if ready and v[k-1]<lo+.5*amp<=v[k]:
                candidate=t[k-1]+(t[k]-t[k-1])*(lo+.5*amp-v[k-1])/(v[k]-v[k-1])
            if ready and candidate is not None and v[k]>=lo+.65*amp:
                out.append(candidate);ready=False
    return np.array(out),amp

def describe(t,signals):
    keep=t>=2.
    t=t[keep]; events={};out={}
    for name,v in signals.items():
        ev,amp=crossings(t,v[keep]);events[name]=ev;intervals=np.diff(ev)
        out[name]=dict(swing_mV=amp,onsets_s=ev.tolist(),period_s=float(np.median(intervals)) if len(intervals)>=3 else None,
                       cv=float(np.std(intervals)/np.mean(intervals)) if len(intervals)>=3 else None)
    rg=events["rg"];pf=events["pf"];phases=[]
    for a,b in zip(rg,rg[1:]):
        within=pf[(pf>=a)&(pf<b)]
        if len(within)==1:phases.append((within[0]-a)/(b-a))
    z=np.mean(np.exp(2j*np.pi*np.array(phases))) if phases else 0
    out["lock"]=dict(cycles=len(rg)-1 if len(rg) else 0,paired=len(phases),phase=float((np.angle(z)/(2*np.pi))%1) if phases else None,
                     resultant=float(abs(z)) if phases else None)
    return out

def native(S,R):
    home=R/"Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031"
    source=home/"W2L_VirtualWalker_Newer_Standalone.asim"
    mod=next(m for m in ET.parse(source).iter("NeuralModule") if m.findtext("ModuleName")=="IntegrateFireSim")
    nodes={n.findtext("Name"):n for n in mod.iter("Neuron")}
    types={s.findtext("ID"):s for s in mod.findall("Synapses/NonSpikingSynapses/SynapseType")}
    def edge(pre,post):
        row=next(x for x in mod.iter("Connexion") if x.findtext("SourceID")==nodes[pre].findtext("ID") and x.findtext("TargetID")==nodes[post].findtext("ID"))
        return [float(types[row.findtext("SynapseTypeID")].findtext(k)) for k in ("SynAmp","ThreshV","SaturateV","Equil")]
    def num(x,k):return float(x.findtext(k))
    def cell(n):
        assert num(n,"Size")==1
        return dict(rest=num(n,"RestingPot"),C=num(n,"TimeConst")/1000,leak=1.,bias=num(n,"TonicStimulus"))
    route=["R RG flx","R Knee PF flx","R Knee MN flx"];p,n=[nodes[k] for k in route[1:]]
    ac=p.find("CaActivation");de=p.find("CaDeactivation")
    cal=dict(g=num(p,"GMaxCa"),vm=num(ac,"MidPoint"),sm=num(ac,"Slope"),tm=num(ac,"TimeConstant")/1000,
             vh=num(de,"MidPoint"),sh=num(de,"Slope"),th=num(de,"TimeConstant")/1000,E=num(mod,"CaEquilPot"))
    assert num(n,"GMaxCa")==0
    result=local_solution([cell(p),cell(n)],[edge(*route[:2]),edge(*route[1:])],cal)
    base=S/"virtual_walker_20261031/runs/W2L_VirtualWalker_Newer/canonical108_ground_baseline_v1"
    meta=read(base/"RESULT.json");assert meta["source_sha256"]==digest(source) and meta["neural_time_scale"]==1
    with np.load(base/"trajectory.npz",allow_pickle=False) as d:
        names=list(d["neuron_names"]);t=d["t"];signals={key:d["neuro"][:,names.index(name)] for key,name in zip(("rg","pf","mn"),route)}
    return dict(route=route,local=result,Ia=edge("R Knee ext Ia",route[-1]),native_source_sha256=digest(source),
                timing=describe(t,signals),archive=str(base),assessment=read(base/"ASSESSMENT.json")),t,signals

def gait(S,family,trial,tau_override,seconds,pf_scale,rg_pf_scale,drive):
    sys.path.insert(0,str(S/"fsa_design_20261101"))
    import gait_dissertation_topology_audit as reconstruction
    from gait_topology_audit import raw
    from sparse_pairwise_eval import SparsePairwiseForward
    networks=[]
    def capture(net):
        networks.append(net);return raw(net)
    with patch("gait_topology_audit.raw",capture):
        audit=reconstruction.audit(family,"full")
    net=networks[0];c=net.compiled;names=[p["name"] for p in net.net.populations]
    pf={"w2lvar":"PF_KNEE-F_r","s3k":"PF_F1_r","syn6":"PF_S4_r"}[family]
    route=["RG_F_r",pf,"MN_bifemsh_r"]; r,p,m=[names.index(n) for n in route]
    def edge(i,j):
        assert c.g_max_non[j,i]>0
        return [float(x[j,i]) for x in (c.g_max_non,c.e_lo,c.e_hi,c.del_e)]
    def cell(i):
        assert np.all(c.g_ion[:,i]==0)
        return dict(rest=float(c.V_rest[i]),C=float(c.c_m[i]),leak=float(c.g_m[i]),bias=float(c.i_b[i]))
    local=local_solution([cell(p),cell(m)],[edge(r,p),edge(p,m)])
    recipe=audit["recipe"]["merged_parameters"];rg_ids=[i for i,n in enumerate(names) if n.startswith("RG_") and np.any(c.g_ion[:,i]!=0)]
    scale={"low":.85,"nominal":1.,"high":1.15}[trial]
    base_tau=float(c.tau_max_b[0,r]);assert len(rg_ids)==4
    if tau_override is not None:
        scale=tau_override/base_tau
    c.tau_max_b[:,rg_ids]*=scale
    if rg_pf_scale!=1.:
        for side in ('r','l'):
            source=names.index('RG_F_'+side);dest=names.index(pf[:-1]+side)
            c.g_max_non[dest,source]*=rg_pf_scale
    if pf_scale!=1.:
        for pname in (pf,pf[:-1]+"l"):
            j=names.index(pname);c.c_m[j]*=pf_scale;c.time_factor_membrane[j]=c.dt/c.c_m[j]
    net.compiled=SparsePairwiseForward(c);u=net.make_inputs();drive=recipe["drive"] if drive is None else drive;u[net.input_index("DRIVE")]=drive
    dt=float(c.dt);assert dt==.002;t=(np.arange(round(seconds/dt))+1)*dt
    trace=np.empty((len(t),3))
    for k in range(len(t)):
        v=net.step(u)
        if not np.all(np.isfinite(v)):raise ArithmeticError(f"Nonfinite state at {t[k]} s")
        trace[k]=v[[r,p,m]]
    signals=dict(zip(("rg","pf","mn"),trace.T));top=audit["actual_neural_topology"]
    history=audit["historical_metrics_records"][0]["metrics"]["kine_components"]
    return dict(route=route,drive_nA=drive,local_nominal_parameters=True,local=local,rg_pf_scale=rg_pf_scale,pf_scale=pf_scale,trial=trial,rg_tau_s=base_tau*scale,base_tau_s=base_tau,settings={k:recipe[k] for k in ("drive","rg_nap_h","rg_to_pf","desc_e","desc_f")},
                census=[top["nodes"],top["nonzero_pairs"]],direct_central=top["direct_central"],historical=history,
                source_sha256=audit["source_and_artifact_sha256"],timing=describe(t,signals)),t,signals

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("family",choices=["W2L","w2lvar","s3k","syn6"])
    parser.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results")
    parser.add_argument("--trial",choices=["low","nominal","high"],default="nominal");parser.add_argument("--repeat",action="store_true");parser.add_argument("--tau",type=float);parser.add_argument("--drive",type=float);parser.add_argument("--pf-scale",type=float,default=1.);parser.add_argument("--rg-pf-scale",type=float,default=1.);parser.add_argument("--seconds",type=float,default=12.)
    args=parser.parse_args();S=args.repo/"Code/MuJoCo_SNS/spinal"
    result,t,signals=native(S,args.repo) if args.family=="W2L" else gait(S,args.family,args.trial,args.tau,args.seconds,args.pf_scale,args.rg_pf_scale,args.drive)
    args.out.mkdir(exist_ok=True,parents=True)
    label=args.trial if args.tau is None else f"tau{args.tau:.8f}"
    if args.pf_scale!=1.:label+=f"_pf{args.pf_scale:.7f}"
    if args.rg_pf_scale!=1.:label+=f"_gain{args.rg_pf_scale:.7f}"
    if args.drive is not None:label+=f"_drive{args.drive:g}"
    if args.seconds!=12.: label+=f"_{args.seconds:g}s"
    name=args.family+"_"+label+("_repeat" if args.repeat else "")
    np.savez_compressed(args.out/(name+".npz"),t=t,**signals)
    (args.out/(name+".json")).write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(name,result["route"],result["local"]["poles"],result["timing"]["rg"]["period_s"],result["timing"]["lock"])
if __name__=="__main__":main()

