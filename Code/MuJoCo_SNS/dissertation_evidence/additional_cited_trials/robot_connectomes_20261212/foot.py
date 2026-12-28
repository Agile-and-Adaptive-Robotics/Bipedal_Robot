from paths_local import *
import numpy as np,mujoco
assert mujoco.__version__=='2.3.7'
source=read(y7/'provenance.json')['sha256']
for f in ['native_bpa.json','native_bpa_channels.npz']:
 path=Path('joint')/f
 assert digest(y7/path)==source[str(path)]
assert digest(xml)==meta['source_hashes'][str(xml)]
m=mujoco.MjModel.from_xml_path(str(xml))
old=sp.parent/'robot_torso/ah001_neural.xml'
mo=mujoco.MjModel.from_xml_path(str(old))
archive=y7/'joint/native_bpa_channels.npz'
data=np.load(archive)
print(data.files[:8])
q=data['qpos']
assert q.shape==(14000,m.nq) and np.isfinite(q).all()
assert m.opt.timestep==meta['physics_dt_s']==.002
rows=[]
for side in ['r','l']:
 for a in ['ankle_sagittal','subtalar','mtp']:
  name=a+'_'+side
  j=m.joint(name)
  assert j.type[0]==mujoco.mjtJoint.mjJNT_HINGE and mujoco.mj_name2id(mo,mujoco.mjtObj.mjOBJ_JOINT,name)<0
  v=np.rad2deg(q[:,int(j.qposadr[0])])
  lo,hi=np.rad2deg(j.range)
  row=dict(name=name,body=m.body(int(j.bodyid[0])).name,minimum_deg=v.min(),maximum_deg=v.max(),range_deg=[lo,hi] if j.limited[0] else None,below=int((v<lo).sum()) if j.limited[0] else None,above=int((v>hi).sum()) if j.limited[0] else None)
  rows.append(row)
print(rows)
save(out/'foot_check.json',dict(model=str(xml),model_sha256=digest(xml),old_model=str(old),old_nq=mo.nq,old_nv=mo.nv,new_nq=m.nq,new_nv=m.nv,archive=str(archive),archive_sha256=digest(archive),verified_against=str(y7/'provenance.json'),model_record=str(y7/'joint/native_bpa.json'),samples=len(q),dt_s=m.opt.timestep,version=mujoco.__version__,joints=rows))
checkpoint('# Controller drawings and foot inspection\n\nThe Y7 model matches the recorded XML hash. Both the run description and full-rate position archive match the handoff hashes. Six hinge joints moved in 14,000 samples. See foot_check.json for MTP limit excursions. No forward trial or model edit.')

