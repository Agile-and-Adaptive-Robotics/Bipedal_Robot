"""Small-signal two-port reduction of the complete native nonspiking W2L network."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
os.environ["CONDA_PREFIX"]=str(Path(sys.executable).parent)
import numpy as np

def calculate(repo, voltage):
    home=repo/"Code/MuJoCo_SNS/spinal/virtual_walker_20261031"
    sys.path.insert(0,str(home))
    from native_kernel import NativeController
    audit=json.loads((home/"runs/W2L_VirtualWalker_Newer/IMPORT_AUDIT.json").read_text())
    src=repo/"Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer_Standalone.asim"
    assert hashlib.sha256(src.read_bytes()).hexdigest()==audit["source_sha256"]
    net=NativeController(src,audit["muscles"])
    n=len(net.names);ions=net.params[:,3]>0;ix=np.flatnonzero(ions);ng=len(ix)
    rest,tv,size,ca,vm,sm,tm,vh,sh,th,eca=net.params.T
    v=np.full(n,voltage)
    # Only the actual motor neurons get the motor operating potential.
    motor={net.names[index] for index,_,_ in net.outputs}
    for name in motor:v[net.names.index(name)]=-61.25
    def gates(v):
        z=np.stack((np.exp(-sm[ix]*(v[ix]-vm[ix])),.5*np.exp(-sh[ix]*(v[ix]-vh[ix]))))
        target=1/(1+z)
        tau=target*np.sqrt(z)*np.array([tm[ix],th[ix]])/1000
        return target,tau
    (m,h),tau=gates(v)
    pre,post,g,lo,hi,E=net.edges.T;pre=pre.astype(int);post=post.astype(int)
    assert not np.any((v[pre]==lo)|(v[pre]==hi))
    S=np.clip((v[pre]-lo)/(hi-lo),0,1)
    def currents(x):
        u=x[:n];a,b=x[n:].reshape(2,ng)
        I=size*(rest-u)+net.tonic
        opening=np.clip((u[pre]-lo)/(hi-lo),0,1)
        np.add.at(I,post,size[post]*g*opening*(E-u[post]))
        I[ix]+=size[ix]*ca[ix]*a*b*(eca[ix]-u[ix])
        return np.r_[I,(gates(u)[0]-np.array([a,b])).ravel()]
    x=np.r_[v,m,h];hold=-currents(x)[:n]
    mass=np.r_[size*tv/1000,tau.ravel()]
    K=np.diag(np.r_[size,np.ones(2*ng)])
    np.add.at(K,(post,post),size[post]*g*S)
    np.add.at(K,(post,pre),-size[post]*g*(E-v[post])/(hi-lo)*((S>0)&(S<1)))
    K[ix,ix]+=size[ix]*ca[ix]*m*h
    for off,other,slope,gate in ((0,h,sm[ix],m),(ng,m,sh[ix],h)):
        gi=n+off+np.arange(ng)
        K[ix,gi]=-size[ix]*ca[ix]*other*(eca[ix]-v[ix])
        K[gi,ix]=-slope*gate*(1-gate)
    eps=1e-5
    J=np.column_stack([(currents(x+eps*t)-currents(x-eps*t))/(2*eps) for t in np.eye(len(x))])
    np.testing.assert_allclose(-K,J,atol=2e-7,rtol=2e-7)
    i=net.names.index("R RG flx");j=net.names.index("R Knee MN flx")
    ports=[i,j];internal=np.setdiff1d(np.arange(len(x)),ports)
    M=np.diag(mass);Q=np.eye(len(x))[:,ports]
    def response(s):
        Y=K+s*M
        P=Y[np.ix_(ports,ports)]
        B=Y[np.ix_(ports,internal)]
        C=Y[np.ix_(internal,ports)]
        D=Y[np.ix_(internal,internal)]
        reduced=P-B@np.linalg.solve(D,C)
        Z=np.linalg.solve(reduced,np.eye(2))
        np.testing.assert_allclose(Z,Q.T@np.linalg.solve(Y,Q),atol=1e-10,rtol=1e-10)
        return Z
    z0=response(0)
    zprime=-Q.T@np.linalg.solve(K,M@np.linalg.solve(K,Q))
    resistance=z0[1,1];cap=-zprime[1,1]/resistance**2
    trans=z0[1,0];delay=-zprime[1,0]/trans
    eig=np.linalg.eigvals(-K/mass[:,None])
    samples=[]
    for f in (0.01,.1,1,5):
        s=2j*np.pi*f;z=response(s)
        approx=resistance/(1+s*resistance*cap)
        samples.append(dict(hz=f,Z_abs=abs(z[1,1]),Z_phase=np.angle(z[1,1],deg=True),
                            Z_relative_error=abs(approx-z[1,1])/abs(z[1,1]),
                            trans_abs=abs(z[1,0]),trans_phase=np.angle(z[1,0],deg=True),
                            trans_relative_error=abs(trans/(1+s*delay)-z[1,0])/abs(z[1,0])))
    return dict(voltage=voltage,motor_voltage=-61.25,neurons=n,active_gates=2*ng,edges=len(pre),
                source_sha256=audit["source_sha256"],sloping_edges=int(((S>0)&(S<1)).sum()),
                max_real_pole=float(eig.real.max()),unstable_modes=int((eig.real>0).sum()),
                R_Mohm=resistance,C_uF=cap,tau_s=resistance*cap,transfer_Mohm=trans,transfer_tau_s=delay,
                clamp_gain=z0[1,0]/z0[0,0],samples=samples,current_names=net.names,holding_nA=hold.tolist(),
                state_count=len(x),jacobian_error=float(np.max(abs(K+J))))
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"))
    ap.add_argument("--out",type=Path,default=Path(__file__).parent/"results")
    ap.add_argument("--voltage",type=float,default=-55.25)
    args=ap.parse_args();d=calculate(args.repo,args.voltage)
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/"whole_network_ports.json").write_text(json.dumps(d,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in d.items() if k not in ("current_names","holding_nA")},indent=2))

