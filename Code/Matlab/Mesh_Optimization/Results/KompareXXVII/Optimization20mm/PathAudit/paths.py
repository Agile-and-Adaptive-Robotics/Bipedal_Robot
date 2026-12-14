"""Stock OpenSim paths and saved centerlines at the Routing27 coordinates."""
from pathlib import Path
import csv, json, itertools, time
import numpy as np
import opensim as osim
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
MO=BASE.parents[2]
ROOT=MO.parents[2]
CAMP=MO/'Functional_Routing_20261027/campaign_20261103'
GEOM=Path('C:/OpenSim 4.6/Geometry')
MODEL=ROOT/'Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim'
osim.Logger.setLevelString('error')
osim.ModelVisualizer.addDirToGeometrySearchPaths(str(GEOM))
names=['lumbar_extension','lumbar_bending','lumbar_rotation']
bounds=np.array([json.loads((MO/'Routing27/actuator_map_27.json').read_text())['rom_table_deg'][n] for n in names])
axes=[np.arange(a,b+1) for a,b in bounds]
def fetch(site):
    rows=list(csv.DictReader((BASE/'summary.csv').open()))
    return json.loads((BASE/Path(next(r['result_file'] for r in rows if r['site']==site)).with_suffix('.json').name).read_text())
def save(name,data):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
def log(s):
    print(s,flush=True)
    for f in (HERE/'CHECKPOINT.md',BASE/'CHECKPOINT.md'):
        with f.open('a',encoding='utf-8') as fp:fp.write(f"- {time.strftime('%Y-%m-%d %H:%M:%S')} {s}\n")
def xyz(v):return np.array([v.get(i) for i in range(3)])
def station(model,state,b,r,ref='pelvis'):
    return xyz(model.getBodySet().get(b).findStationLocationInAnotherFrame(state,osim.Vec3(*r),model.getBodySet().get(ref)))
def setpose(m,s,coords,vals):
    for c,q in zip(coords,vals):m.getCoordinateSet().get(c).setValue(s,np.deg2rad(float(q)),False)
    m.realizePosition(s)
def newmodel():
    model=osim.Model(str(MODEL)); pointsets={}
    with (BASE/'point_changes.csv').open() as f:
        for row in csv.DictReader(f):
            body=dict(femur='femur_r',tibia='tibia_r',calcnSub='calcn_r',calcn='calcn_r',femurB='femur_r').get(row['frame'],row['frame'])
            if body=='tibia_rigid':continue
            for tag,prefix in [('start','start_'),('optimized','')]:
                key=tag+'_'+row['site']
                pointsets.setdefault(key,[]).append((body,[float(row[prefix+a+'_m']) for a in 'xyz']))
    # The survey dropped the subtalar transform for gastrocnemius. Keep
    # those ankle-centered attachments as distinct diagnostic paths.
    for tag in ('start','optimized'):
        pointsets[tag+'_ankle_frame_med_gas_r']=[
          ('talus_r' if body=='calcn_r' else body,loc) for body,loc in pointsets[tag+'_med_gas_r']]
    for key,pts in pointsets.items():
        path=osim.PathActuator();path.setName(key);path.setOptimalForce(1.0)
        for i,(b,loc) in enumerate(pts):
            path.addNewPathPoint(key+'_'+str(i+1),model.getBodySet().get(b),osim.Vec3(*loc))
        model.addForce(path)
    model.finalizeConnections();s=model.initSystem()
    for key in pointsets:
        p=osim.PathActuator.safeDownCast(model.getForceSet().get(key))
        ap=p.updGeometryPath().upd_Appearance()
        ap.set_color(osim.Vec3(*([.88,.29,.06] if key.startswith('optimized') else [.02,.42,.66])))
        if key.endswith('med_gas_r'):ap.set_visible('ankle_frame' in key)
    for j in range(model.getMuscles().getSize()):
        model.updMuscles().get(j).updGeometryPath().upd_Appearance().set_visible(False)
    model.setName('Routing27_visual_geometry_only')
    model.printToXML(str(HERE/'path_comparison.osim'))
    for j in pointsets:
        ap=osim.PathActuator.safeDownCast(model.updForceSet().get(j)).updGeometryPath().upd_Appearance()
        ap.set_visible(j.endswith('ercspn_r'))
    model.printToXML(str(HERE/'lumbar_paths.osim'))
    (HERE/'paths.json').write_text(json.dumps(pointsets,indent=1))
    return pointsets
def moments(q,points):
    # Station position and joint axes of Gait2392's Z-X-Y spatial transform.
    e,b,r=np.deg2rad(np.moveaxis(np.asarray(q),-1,0))
    x,y,z=points[1]; X=x*np.cos(r)+z*np.sin(r);Z=-x*np.sin(r)+z*np.cos(r)
    Y=y*np.cos(b)-Z*np.sin(b);Z=y*np.sin(b)+Z*np.cos(b)
    P=np.stack([X*np.cos(e)-Y*np.sin(e),X*np.sin(e)+Y*np.cos(e),Z],-1)
    line=points[0]-np.array([-.1007,.0815,0])-P
    L=np.linalg.norm(line,axis=-1)
    torque=np.cross(P,line)/L[...,None];tx,ty,tz=np.moveaxis(torque,-1,0)
    return L,np.stack([tz,tx*np.cos(e)+ty*np.sin(e),(-tx*np.sin(e)+ty*np.cos(e))*np.cos(b)+tz*np.sin(b)],-1)
def main():
    pointsets=newmodel()
    m=osim.Model(str(HERE/'path_comparison.osim'));s=m.initSystem()
    stim=m.getMuscles().get('ercspn_r');curve=osim.ActiveForceLengthCurve()
    geom={key:np.array([row[1] for row in value]) for key,value in pointsets.items() if key.endswith('ercspn_r')}
    v=fetch('ercspn_r')
    ref=geom['start_ercspn_r'];opt=geom['optimized_ercspn_r']
    np.testing.assert_allclose(opt,v['points_m'])
    grid=np.stack(np.meshgrid(*axes,indexing='ij'),-1)
    stats=[];tests=[]; records={}
    for key,points in geom.items():
        L,arm=moments(grid,points);records[key]=L
        for n in (1,2,3):
            for idx in itertools.combinations(range(3),n):
                q=grid.copy()
                for j in set(range(3))-set(idx):q[...,j]=0
                vals=moments(q,points)[0]
                rec=dict(route=key,axes='+'.join(names[i] for i in idx))
                for sign,label in [(1,'min'),(-1,'max')]:
                    initial=q.reshape(-1,3)[np.argmin(sign*vals)]
                    res=minimize(lambda u:1000*sign*moments(u,points)[0],initial,bounds=[bounds[j] if j in idx else (0,0) for j in range(3)],method='L-BFGS-B')
                    rec[label+'_mm']=float(sign*res.fun)
                    for k,name in enumerate(names):rec[label+'_'+name]=res.x[k]
                    tests.append(res.x)
                rec['travel_mm']=rec['max_mm']-rec['min_mm'];stats.append(rec)
    save('length_extrema.csv',stats)
    np.savez_compressed(HERE/'lengths_3d.npz',angles_deg=grid,**records)
    for key,pts in geom.items():
        cable=osim.PathActuator.safeDownCast(m.getForceSet().get(key))
        for vals in [*tests,[-11,8,-13],[13,-5,6],[0,0,0]]:
            setpose(m,s,names,vals)
            L,arm=moments(vals,pts)
            np.testing.assert_allclose(L,cable.getLength(s),atol=1.e-10)
            np.testing.assert_allclose(arm,[cable.computeMomentArm(s,m.getCoordinateSet().get(c)) for c in names],atol=1e-8)
            if key.startswith('start'):np.testing.assert_allclose(L,stim.getLength(s),atol=1e-10)
    log(f"Saved {grid.size//3} Routing27 lumbar poses per route. Verified extrema, lengths, and moment arms against the OpenSim path objects.")
    for r in stats[7:]:print(r['axes'],r['min_mm'],r['max_mm'],r['travel_mm'])
    chosen=max((r for r in stats[7:] if r['axes'].count('+')==1),key=lambda r:r['travel_mm'])
    assert chosen['axes']=='+'.join(names[:2]),chosen
    def at(q):
        setpose(m,s,names,q);length=stim.getLength(s)
        ce=(length-stim.getTendonSlackLength())/stim.getOptimalFiberLength()
        force=stim.getMaxIsometricForce()*curve.calcValue(osim.Vector(1,ce))
        r=[stim.computeMomentArm(s,m.getCoordinateSet().get(c)) for c in names]
        l,a=moments(q,opt)
        return dict(E=q[0],B=q[1],R=q[2],human_L=length,opt_L=l,human_N=force,
                    human_E=force*r[0],human_B=force*r[1],human_R=force*r[2],arm_E=a[0],arm_B=a[1],arm_R=a[2])
    matches=json.loads((CAMP/'targets_v2/ercspn_signed_targets.json').read_text())['cells']
    error=max(abs(at([t['requested_deg'],0,0])['human_E']-t['tau_target_Nm']) for t in matches)
    assert error<1e-6,error
    # Use a half-degree grid, with the integer-degree subset for a coarser estimate.
    rows=[at([e,b,0]) for e in np.arange(-20,15.1,.5) for b in np.arange(-15,15.1,.5)]
    save('target_2d.csv',rows)
    log(f"OpenSim computed human torques on {len(rows)} extension and bending pairs at zero rotation. Maximum reference error {error:.3g} N m at the nine original target angles.")
if __name__=='__main__':main()

