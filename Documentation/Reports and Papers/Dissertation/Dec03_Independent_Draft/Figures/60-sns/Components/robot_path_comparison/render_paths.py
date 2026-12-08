from pathlib import Path
import os,json,xml.etree.ElementTree as ET
os.environ['CONDA_PREFIX']=r'D:\Anaconda\envs\myo'
import opensim as osim
import pyvista as pv
import numpy as np
import mujoco
from PIL import Image
t=Path(__file__).parent
repo=Path(r'D:\GitHub\Bipedal_Robot')
base=repo/'Solid_Models/OpenSim/Gait2392_Robotbody'
src=base/'gait2392_robotbody.osim'
osim.Logger.setLevelString('error')
geometry=[base/'Geometry',Path(r'C:\OpenSim 4.6\Geometry'),base]
for path in geometry:osim.ModelVisualizer.addDirToGeometrySearchPaths(str(path))
root=ET.parse(src).getroot()
muscles=[x for x in root.findall('.//ForceSet/objects/*')if 'Muscle' in x.tag]
enabled={m.get('name')for m in muscles if m.findtext('appliesForce','true')=='true'}
right={n for n in enabled if n.endswith('_r')}
assert len(right)==27
assert not any(n.startswith(('glut_med','glut_min','add_brev'))for n in right)
model=osim.Model(str(src));state=model.initSystem();model.realizePosition(state)
plot=pv.Plotter(off_screen=True,window_size=(1000,1500))
plot.set_background('white')
for i in range(model.getBodySet().getSize()):
 body=model.getBodySet().get(i)
 for j in range(body.getPropertyByName('attached_geometry').size()):
  component=body.get_attached_geometry(j)
  mesh=osim.Mesh.safeDownCast(component)
  if mesh is None:continue
  name=Path(mesh.get_mesh_file())
  path=next((p/name for p in geometry if (p/name).is_file()),None)
  if path is None:raise FileNotFoundError(name)
  poly=pv.read(path)
  scale=np.array([mesh.get_scale_factors().get(k)for k in range(3)])
  X=mesh.getFrame().getTransformInGround(state)
  rot=np.array([[X.R().get(a,b)for b in range(3)]for a in range(3)])
  trans=np.array([X.p().get(k)for k in range(3)])
  poly.points=(poly.points*scale)@rot.T+trans
  plot.add_mesh(poly,color='#d5d6cf',smooth_shading=True,ambient=.35,diffuse=.65)
rendered=[]
for i in range(model.getMuscles().getSize()):
 muscle=model.getMuscles().get(i);name=muscle.getName()
 if name not in enabled:continue
 pp=muscle.getGeometryPath().getCurrentPath(state)
 pts=np.array([[pp.get(j).getLocationInGround(state).get(k)for k in range(3)]for j in range(pp.getSize())])
 if len(pts)>1:
  plot.add_mesh(pv.lines_from_points(pts).tube(radius=.0020),color='#af3632',smooth_shading=True)
  rendered.append(name)
assert len([n for n in rendered if n.endswith('_r')])==27
bounds=plot.bounds
center=np.array([(bounds[0]+bounds[1])/2,(bounds[2]+bounds[3])/2,(bounds[4]+bounds[5])/2])
plot.camera_position=[center+np.array([2.6,.15,2.6]),center,(0,1,0)]
plot.camera.parallel_projection=True
plot.camera.parallel_scale=(bounds[3]-bounds[2])*.55
plot.screenshot(str(t/'opensim_robot_27.png'),transparent_background=True)
plot.close()
# Render the existing converted mechanics with only the defined robot paths visible.
path=base/'mjc/gait2392_robot/gait2392_robot_cvt3.xml'
m=mujoco.MjModel.from_xml_path(str(path));d=mujoco.MjData(m);mujoco.mj_resetDataKeyframe(m,d,0)
keep=right|{n[:-2]+'_l'for n in right}
visible=[]
for i in range(m.ntendon):
 n=m.tendon(i).name
 name=n[:-7]if n.endswith('_tendon')else n
 if name in keep:
  m.tendon_rgba[i]=[.68,.18,.15,1];m.tendon_width[i]=.002
  visible.append(name)
 else:m.tendon_rgba[i,3]=0
assert set(visible)==keep,(len(visible),sorted(keep-set(visible)))
mujoco.mj_forward(m,d)
camera=mujoco.MjvCamera();mujoco.mjv_defaultCamera(camera)
camera.type=mujoco.mjtCamera.mjCAMERA_FREE
camera.azimuth=135;camera.elevation=-12;camera.distance=2.36;camera.lookat[:]=[-.055,0,.85]
m.vis.global_.offwidth=1000;m.vis.global_.offheight=1500
renderer=mujoco.Renderer(m,1500,1000);renderer.update_scene(d,camera)
Image.fromarray(renderer.render()).save(t/'mujoco_robot_27.png')
del renderer
(t/'rendered_paths.json').write_text(json.dumps({'opensim_source':str(src),'opensim_right':sorted(right),'opensim_left':sorted(n for n in rendered if n.endswith('_l')),'mujoco_each_side':27,'mujoco_visible':sorted(visible)},indent=2))
print('Rendered 27 right-side OpenSim robot paths; mirrored MuJoCo panel has 27 per leg.')
