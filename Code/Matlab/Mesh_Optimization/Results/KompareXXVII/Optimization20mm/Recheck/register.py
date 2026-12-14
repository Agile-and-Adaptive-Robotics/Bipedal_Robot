"""Independent home landmarks and through-motion transforms, no dynamics."""
from pathlib import Path
import os,sys,json,hashlib,csv
from scipy.io import savemat
import numpy as np
os.environ['CONDA_PREFIX']=sys.prefix
import mujoco as mj
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'PathAudit'))
from paths import MODEL,ROOT,CAMP,osim,xyz,station,setpose,save as unused
sys.path.insert(0,str(ROOT/'Code/MuJoCo_SNS/robot_torso'))
from robot_kinematics import knee_pose
meta=json.loads((Path.home()/'Dissertation_Handoff/Advisor_Scoring/Dec11_CAD_Stepping/y7/joint/native_bpa.json').read_text(encoding='utf-8-sig'))
xml=Path(meta['model_path'])
sha=hashlib.sha256(xml.read_bytes()).hexdigest()
assert sha==meta['source_hashes'][str(xml)]
m=mj.MjModel.from_xml_path(str(xml));d=mj.MjData(m)
assert mj.__version__=='2.3.7' and m.opt.timestep==.002
o=osim.Model(str(MODEL));s=o.initSystem()
def rel(b,parent):
    a=station(o,s,b,[0.,0.,0.],parent)
    return np.vstack((np.column_stack([*[station(o,s,b,r,parent)-a for r in np.eye(3)],a]),[0,0,0,1]))
def cad(jnt):
    a=d.body('thigh_r')
    R=a.xmat.reshape(3,3).T
    b=d.body('shank_r')
    ct=R@(b.xpos-a.xpos)
    T=np.eye(4);T[:3,:3]=R@b.xmat.reshape(3,3);T[:3,3]=ct
    return T,R@(d.xanchor[m.joint(jnt).id]-a.xpos)
def save(rows):
    with (D/'station_sweep.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def icr(at):
    eps=1.e-5
    P,M=at(eps),at(-eps)
    v=(P[:2,3]-M[:2,3])/(2*eps)
    return 1000*(at(0)[:2,3]+np.array([-v[1],v[0]]))
def robot(a):
    knee_pose(m,d,'r',a)
    return cad('ankle_sagittal_r')[0]
def human(a):
    setpose(o,s,['knee_angle_r'],[np.rad2deg(a)])
    return rel('tibia_r','femur_r')
def main():
    Q=np.arange(0,-120.01,-.5)
    gait=human(0);T0=robot(0)
    _,ank=cad('ankle_sagittal_r')
    ankle_in_shank=T0[:3,:3].T@(ank-T0[:3,3])
    setpose(o,s,['ankle_angle_r'],[0])
    foot=rel('calcn_r','talus_r')
    vals=dict(mjcf=str(xml),sha256=sha,osim=str(MODEL),Gait_tibia_mm=(1000*gait[:3,3]).tolist(),CAD_pin_mm=(1000*T0[:3,3]).tolist(),CAD_ankle_mm=(1000*ank).tolist(),
       delta_mm=(1000*(T0[:3,3]-gait[:3,3])).tolist(),separation_mm=float(1000*np.linalg.norm(T0[:3,3]-gait[:3,3])),CAD_icr_xy_mm=icr(robot).tolist(),gait_icr_xy_mm=icr(human).tolist(),
       heel_to_ankle_mm=(foot[:3,3]*1000).tolist())
    print(vals)
    Ts=[];Hs=[];rows=[];seed=None;loop=m.equality('knee_loop_r').id
    for q in Q:
        seed=knee_pose(m,d,'r',np.deg2rad(q),seed)
        T,a=cad('ankle_sagittal_r')
        H=human(np.deg2rad(q))
        err=np.linalg.norm(d.efc_pos[(d.efc_type==0)&(d.efc_id==loop)])
        assert abs(np.arctan2(T[1,0],T[0,0])-np.deg2rad(q))<1e-7
        assert err<1e-7,err
        Ts.append(T);Hs.append(H)
        rr=dict(deg=q,closure_m=err)
        for k,v in [('cad',T[:3,3]),('gait',H[:3,3]),('delta',T[:3,3]-H[:3,3])]:
            rr.update({k+'_'+ax+'_mm':1000*r for ax,r in zip('xyz',v)})
        rows.append(rr)
    vals['max_loop_error_m']=max(r['closure_m'] for r in rows)
    vals['cad_tibia_from_gait_at_zero']=(np.linalg.inv(T0)@gait).tolist()
    save(rows)
    (D/'registration.json').write_text(json.dumps(vals,indent=2))
    savemat(D/'stations.mat',dict(q=Q[::-1],robot=np.stack(Ts[::-1],2),gait=np.stack(Hs[::-1],2),ankle=ankle_in_shank,heel=foot))
    with (D/'CHECKPOINT.md').open('a') as f:f.write('- Registered Gait2392 and the Y7 model using 241 right knee poses. Saved station_sweep.csv and registration.json.\n')
if __name__=='__main__':main()
