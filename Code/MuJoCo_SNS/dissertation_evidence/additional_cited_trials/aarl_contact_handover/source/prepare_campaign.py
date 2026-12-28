from pathlib import Path
import json
R=Path(r'D:\Users\Ben Bolen\CAD3DOF_20261102\contact_handover_20261103')
old=Path(r'D:\Users\Ben Bolen\CAD3DOF_20261102\anatomical_revision\source\control_substep.py').read_text()
old=old.replace("    if not 0<=args.activation_floor<1:","    if args.contact_full_force <= args.contact_gate_threshold or args.contact_transfer_tau <= 0:raise ValueError('Invalid handover calibration')\n    if not 0<=args.activation_floor<1:")
old=old.replace("'foot_torque_actual')}","'foot_torque_actual','contact_confidence','stance_load_request','knee_velocity')}")
old=old.replace("    previous_vertical_force=args.support_start*weight", "    previous_vertical_force=args.support_start*weight\n    filtered_stance_load=np.zeros(2);contact_confidence=np.zeros(2);stance_load_request=np.zeros(2)\n    max_knee_every_step=np.full(2,-np.inf);minimum_prediction=np.inf")
start=old.index("                shares=np.maximum(1.-phase,.05)")
end=old.index("            matrix=null.T@dynamic.moment_arms",start)
old=old[:start]+'''                # Continuous measured-contact confidence. Normalizing confidence
                # itself would wrongly restore full load at first light touch.
                force_per_leg=loads.sum(axis=1)
                u=np.clip((force_per_leg-args.contact_gate_threshold)/
                    (args.contact_full_force-args.contact_gate_threshold),0.,1.)
                contact_confidence=u*u*(3.-2.*u)
                preferred=np.maximum(1.-phase,.05) if walking else np.ones(2)
                if walking and args.pattern=='event' and args.unload_swing:
                    preferred=(~rg_swing).astype(float)
                    if preferred.sum()==0:preferred=np.ones(2)
                available=(contact_confidence>0).astype(float)
                preferred*=available
                if preferred.sum()==0:preferred=available
                preferred/=max(float(preferred.sum()),1.)
                unsupported=max(0.,weight-previous_vertical_force)
                goal=unsupported*preferred*contact_confidence
                alpha=-np.expm1(-5.*neural_dt/args.contact_transfer_tau)
                filtered_stance_load+=alpha*(goal-filtered_stance_load)
                # Remove unsupported feedforward as measured contact vanishes;
                # this ceiling cannot create a positive first-contact jump.
                filtered_stance_load=np.minimum(filtered_stance_load,unsupported*contact_confidence)
                stance_load_request=filtered_stance_load.copy()
                for si,bid in enumerate(foot_ids):
                    jac=np.zeros((3,model.nv));angular=np.zeros_like(jac)
                    mujoco.mj_jacBodyCom(model,data,jac,angular,bid)
                    desired_torque-=args.load_compensation*min(1.,t/2.)*stance_load_request[si]*jac[1]
''' +old[end:]
needle="data.qfrc_actuator[model.jnt_dofadr[foot_joint_ids]].copy())"
assert needle in old
old=old.replace(needle,"data.qfrc_actuator[model.jnt_dofadr[foot_joint_ids]].copy(),contact_confidence.copy(),stance_load_request.copy(),[dynamic.coordinate_gradients['knee_angle_'+side]@data.qvel for side in ('r','l')])")
needle="""        for substep in range(args.physics_substeps):
            if substep:
                dynamic.update(data);data.qfrc_applied[:]=0;dynamic.apply_force_correction(data)
            mujoco.mj_step(model,data)
        if max(dynamic.coordinates(data).values())>1e-5:failed='knee hyperextension guard';break"""
assert needle in old
old=old.replace(needle,"""        for substep in range(args.physics_substeps):
            if substep:
                dynamic.update(data);data.qfrc_applied[:]=0;dynamic.apply_force_correction(data)
            angles=np.array(list(dynamic.coordinates(data).values()))
            velocities=np.array([dynamic.coordinate_gradients['knee_angle_'+side]@data.qvel for side in ('r','l')])
            prediction=angles+model.opt.timestep*np.maximum(velocities,0.)
            if max(prediction)>-args.knee_guard_margin:
                failed='predictive knee flexion safety margin';break
            mujoco.mj_step(model,data)
            actual=np.array(list(dynamic.coordinates(data).values()));max_knee_every_step=np.maximum(max_knee_every_step,actual)
            if max(actual)>-args.knee_guard_margin:
                failed='knee flexion safety margin';break
        if failed is not None:break
        if max(dynamic.coordinates(data).values())>1e-5:failed='knee hyperextension guard';break""")
old=old.replace("summary=dict(neural_dt_s=", "summary=dict(max_knee_every_physics_step_rad=max_knee_every_step.tolist(),contact_handover='smoothstep measured-force confidence times phase preference; first-order 50 ms transfer with instantaneous contact ceiling; no renormalization of confidence',neural_dt_s=")
old=old.replace("contact_compensation='Planned stance-load feedforward; zero if total measured foot normal force is <= contact_gate_threshold. Not measured-wrench inverse dynamics.'", "contact_compensation='Phase-planned stance loads multiplied by smooth measured-contact confidence and transferred with an explicit time constant; capped by current contact confidence; no external force added.'")
old=old.replace("    parser.add_argument('--contact-gate-threshold'", "    parser.add_argument('--contact-full-force',type=float,default=40.,help='Normal force N for full smooth contact confidence')\n    parser.add_argument('--contact-transfer-tau',type=float,default=.05,help='Planned stance-load handover time constant s')\n    parser.add_argument('--knee-guard-margin',type=float,default=.01745329252,help='Stop before knee straightens within this rad margin, with one physics-step velocity prediction')\n    parser.add_argument('--contact-gate-threshold'")
(R/'source/control_smooth.py').write_text(old)
# Generic resumable, bounded per-case executor. No training loop or hidden optimizer.
(R/'source/run_cases.py').write_text('''from pathlib import Path
import os,sys,json,subprocess,concurrent.futures,time,threading
R=Path(__file__).resolve().parent.parent
spec=Path(sys.argv[1]);cases=json.loads(spec.read_text());status={};lock=threading.Lock()
def one(c):
 p=R/'runs'/c['name']
 if p.with_suffix('.json').exists():return
 s=json.loads(Path(c['base']).read_text());o=s['run_options'].copy();o.update(c.get('overrides',{}));o['output']=str(p)
 p.with_suffix('.options.json').write_text(json.dumps({'base':c['base'],'overrides':c.get('overrides',{}),'run_options':o},indent=2))
 cmd=[sys.executable,str(R/'source/control_smooth.py')]
 for k,v in o.items():
  if v is None or v is False:continue
  cmd.append('--'+k.replace('_','-'))
  if v is not True:cmd.append(str(v))
 env=os.environ.copy();env['CONDA_PREFIX']=str(Path(sys.executable).parent)
 with p.with_suffix('.console.txt').open('w')as f:
  pr=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
  with lock:status[c['name']]={'state':'running','pid':pr.pid};spec.with_suffix('.status.json').write_text(json.dumps(status,indent=2))
  try:code=pr.wait(timeout=450)
  except subprocess.TimeoutExpired:pr.kill();code=-1
 a=json.loads(p.with_suffix('.json').read_text())if code==0 else{}
 with lock:status[c['name']]={'state':'done','code':code,'failed':a.get('failed','process failure'if code else None),'duration':a.get('duration_simulated_s'),'wall_s':a.get('wall_s')};spec.with_suffix('.status.json').write_text(json.dumps(status,indent=2))
 print(c['name'],status[c['name']],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(one,cases))
''')
b=Path(r'D:\Users\Ben Bolen\CAD3DOF_20261102\anatomical_revision\runs')
cases=[dict(name='smooth80',base=str(b/'phase_contact80_width.json')),dict(name='old_failure01_smooth80',base=str(b/'validation80/basin_01.json')),dict(name='smooth75',base=str(b/'phase_contact80_width.json'),overrides=dict(support=.65,support_cap=.75))]
(R/'source/initial_cases.json').write_text(json.dumps(cases,indent=2))
compile(old,'control_smooth.py','exec')
print('Built frozen-copy handover repair and three bounded cases.')
