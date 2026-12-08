"""Close the native W2L right knee PF/spindle relay loop at a defined DC point.
Differentiate the source kernel's actual 0.2 ms step independently of the continuous equations.
"""
import argparse,sys,os,json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from solve_networks import read, local_solution

def calculate(root,out):
    S=root/"Code/MuJoCo_SNS/spinal/virtual_walker_20261031"
    sys.path.insert(0,str(S))
    from native_kernel import neural_steps
    source=root/'Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer_Standalone.asim'
    mod=next(n for n in ET.parse(source).iter("NeuralModule") if n.findtext("ModuleName")=="IntegrateFireSim")
    nodes={n.findtext("Name"):n for n in mod.iter("Neuron")}
    names=["R RG flx","R Knee PF flx","R Knee MN flx","R Knee flx Ia"]
    types={t.findtext("ID"):t for t in mod.findall("Synapses/NonSpikingSynapses/SynapseType")}
    edges=[]
    for i,j in [(0,1),(1,2),(1,3),(3,1)]:
        c=next(e for e in mod.iter("Connexion") if e.findtext("SourceID")==nodes[names[i]].findtext("ID") and e.findtext("TargetID")==nodes[names[j]].findtext("ID"))
        typ=types[c.findtext("SynapseTypeID")]
        edges.append([i,j,*[float(typ.findtext(k)) for k in ("SynAmp","ThreshV","SaturateV","Equil")]])
    rows=[]
    for name in names:
        n=nodes[name];ac=n.find("CaActivation");de=n.find("CaDeactivation")
        rows.append([float(n.findtext(k)) for k in ("RestingPot","TimeConst","Size","GMaxCa")]+[float(t.findtext(k)) for t in (ac,de) for k in ("MidPoint","Slope","TimeConstant")]+[float(mod.findtext("CaEquilPot"))])
    rows=np.array(rows);rows[0,0]=-50.;rows[0,3]=0   # ideal voltage source
    edges=np.array(edges); Vp=-57.5; Vi=-50.;u=-50.
    gm=edges[1,2]*(Vp-edges[1,3])/(edges[1,4]-edges[1,3]);Vm=(-100+gm*edges[1,5])/(1+gm)
    z=np.array([np.exp(-rows[1,5]*(Vp-rows[1,4])),.5*np.exp(-rows[1,8]*(Vp-rows[1,7]))])
    g=1/(1+z);tg=g*np.sqrt(z)*rows[1,[6,9]]/1000
    x=np.array([Vp,Vm,*g,Vi]);v=np.array([u,Vp,Vm,Vi])
    bias=v-rows[:,0]
    for i,j,w,lo,hi,e in edges:
        i,j=int(i),int(j);bias[j]-=w*np.clip((v[i]-lo)/(hi-lo),0,1)*(e-v[j])
    bias[1]-=rows[1,3]*np.prod(g)*(rows[1,-1]-Vp)
    A=np.zeros((5,5));C=np.array([0.,1.,0.,0.,0.]);B=np.zeros(5)
    for i,j in ((0,1),(1,2),(4,3)):A[i,i]=-1000/rows[j,1]
    A[0,0]-=1000*rows[1,3]*np.prod(g)/rows[1,1]
    coords={1:0,2:1,3:4}
    for i,j,w,lo,hi,e in edges:
        i,j=int(i),int(j);a=coords[j];tau=rows[j,1]/1000
        A[a,a]-=w*(v[i]-lo)/(hi-lo)/tau
        term=w*(e-v[j])/(hi-lo)/tau
        if i:A[a,coords[i]]+=term
        else:B[a]=term
    for j,sl in enumerate(rows[1,[5,8]]):
        A[2+j,0]=sl*g[j]*(1-g[j])/tg[j];A[2+j,2+j]=-1/tg[j];A[0,2+j]=rows[1,3]*g[1-j]*(rows[1,-1]-Vp)/(rows[1,1]/1000)
    dt=float(mod.findtext("TimeStep"))
    def advance(state,command):
        vp,vm,m,h,vi=state
        vv=np.array([command,vp,vm,vi]);mm=np.array([0.,m,0.,0.]);hh=np.array([0.,h,0.,0.])
        neural_steps(vv,mm,hh,*[np.zeros(4) for _ in range(3)],rows,edges,np.zeros(4),bias,1000*dt,1)
        return np.array([vv[1],vv[2],mm[1],hh[1],vv[3]])
    np.testing.assert_allclose(advance(x,u),x,atol=1e-12)
    eps=1e-5
    Ad=np.column_stack([(advance(x+h*eps,u)-advance(x-h*eps,u))/(2*eps) for h in np.eye(5)])
    Bd=(advance(x,u+eps)-advance(x,u-eps))/(2*eps)
    dc=float(-C@np.linalg.solve(A,B));discrete=float(C@np.linalg.solve(np.eye(5)-Ad,Bd))
    assert abs(dc-discrete)<2e-6
    open_A=A.copy();open_A[0,4]=0.
    out.mkdir(parents=True,exist_ok=True)
    d=dict(names=names,edges=edges.tolist(),voltage=v.tolist(),bias_nA=bias.tolist(),A=A.tolist(),B=B.tolist(),gates=g.tolist(),
           closed_dc=dc,open_dc=float(-C@np.linalg.solve(open_A,B)),poles=np.linalg.eigvals(A).real.tolist(),
           poles_imag=np.linalg.eigvals(A).imag.tolist(),discrete_dc=discrete,spectral_radius=float(max(abs(np.linalg.eigvals(Ad)))),dt=dt)
    (out/"W2L_feedback.json").write_text(json.dumps(d,indent=2),encoding="utf-8");print(d["closed_dc"],d["open_dc"],d["poles"],d["spectral_radius"],d["bias_nA"],A[0,4],A[4,0])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results")
    a=p.parse_args();calculate(a.repo,a.out)

