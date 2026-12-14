"""Fresh-process corrected curriculum with measured harness assistance."""
import os,sys,json,time,hashlib
from pathlib import Path
H=Path(__file__).resolve().parent;S=H.parent
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
os.environ['CONDA_PREFIX']=str(Path(sys.executable).parent);os.environ['AARL_NET']='w2lvar'
sys.path[:0]=[str(H),str(S),str(S/'functional_gait2392')]
path=Path(sys.argv[1]).resolve();cfg=json.loads(path.read_text());out=path.with_suffix('');os.environ['AARL_NPZ']=str(out)+'.npz'
if cfg.get('suppress_inherited_posture',False) and cfg.get('suppress_inherited_posture_mn',False):
    raise ValueError('Choose either the full POSTURE input diagnostic or the POSTURE-to-MN repair, not both')
import numpy as np,mujoco
import controller as C,runner as R,build_network as BN
from mechanics import CoupledArms,JOINTS
from curriculum_metrics import assess
from frontal_metrics import assess_frontal
stage=cfg['stage'];capture={};extra=np.zeros((8500,21));balance_log=np.zeros((8500,8));count=0
if stage in (1,2):
    cfg.setdefault('support_attachment','torso')
    if cfg['support_attachment'] not in ('torso','legacy_pelvis'):
        raise ValueError('Early curriculum support must use torso or an explicit legacy_pelvis replay')
torso_stage=stage in (1,2) and cfg['support_attachment']=='torso'
cfg.setdefault('align_ground_pose',stage>=3)
trace_cells=cfg.get('trace_cells',[]);cell_log=np.zeros((8500,len(trace_cells)))
event_amplitude=float(cfg.get('cross_contact_event_amplitude',0.))
event_log=np.zeros((8500,4)) if event_amplitude>0. else None
regional_log=np.zeros((8500,4)) if cfg.get('regional_contacts',False) else None
if event_amplitude>0. and cfg.get('cross_contact_gain',0.)<=0.:raise ValueError('Contact events require an enabled crossed contact projection')
source_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),H/'controller.py',H/'balance.py',H/'ground_contact_check.py',H/'regional_contacts.py',H/'contact_events.py',H/'bilateral.py',H/'foot_clearance_check.py')}
if torso_stage:
    support_source=S.parent/'torso_support.py'
    source_hashes[support_source.name]=hashlib.sha256(support_source.read_bytes()).hexdigest()
oldpose=R.apply_start_pose
def pose(m,d):
    oldpose(m,d);targets=np.load(H/'runs/targets/targets.npz',allow_pickle=True)
    ar=CoupledArms(m);mean=targets['qpos'][:,ar.addresses].mean(axis=0)
    # The stored reference predates the hip-frame correction of repair 1: its metadata (native_signs)
    # records hip flexion and adduction as negative. The model's hip coordinates are OpenSim's now, so
    # those four rows change sign here. Abduction is then negative (OpenSim), hence the -0.04.
    native=json.loads((H/'runs/targets/metadata.json').read_text()).get('native_signs',{})
    mean=mean*np.array([float(native.get(name,1.)) for name in JOINTS])
    for k in range(7):mean[k]=mean[k+7]=.5*(mean[k]+mean[k+7])
    mean[[1,8]]=-.04;mean[[2,9,5,12,6,13]]=0.
    for label,row in (('hip',0),('knee',3),('ankle',4)):
        if 'start_'+label+'_deg' in cfg:mean[[row,row+7]]=np.radians(cfg['start_'+label+'_deg'])
    d.qpos[ar.addresses]=mean
    if 'start_lumbar_extension_deg' in cfg:d.qpos[m.joint('lumbar_extension').qposadr[0]]=np.radians(cfg['start_lumbar_extension_deg'])
    ar.project(d);mujoco.mj_forward(m,d)
    slides=[m.joint('pelvis_'+axis).id for axis in ('tx','ty','tz')]
    vertical=max(slides,key=lambda j:abs(d.xaxis[j,2]));ad=m.jnt_qposadr[vertical]
    d.qpos[ad]+=cfg.get('height_offset',0.)/d.xaxis[vertical,2]
    ar.project(d);mujoco.mj_forward(m,d)
    if stage>=3 and cfg.get('align_ground_pose',False):
        from physics_fidelity.ground_alignment import align_via_repaired_probe
        capture['ground_alignment']=align_via_repaired_probe(m,d,original_harness,flatten_ankles=True,target_gap_m=cfg.get('initial_foot_gap_m',-.001))
        for name in ('ground_alignment.py','contact_standing_solver.py'):source_hashes[name]=hashlib.sha256((S/'physics_fidelity'/name).read_bytes()).hexdigest()
R.apply_start_pose=pose
original_harness=R.apply_harness
def harness(*args,**kwargs):
    m=original_harness(*args,**kwargs)
    if cfg.get('force_law_parameters_file'):
        parameter_path=Path(cfg['force_law_parameters_file']);spec=json.loads(parameter_path.read_text())
        if spec['format']!='aarl_shared_surrogate_force_law_v1':raise ValueError('Unknown force-law format')
        for family,row in spec['muscles'].items():
            for name in row['actuator_names']:
                i=m.actuator(name).id
                for key in ('gainprm','biasprm','dynprm','lengthrange'):getattr(m,'actuator_'+key)[i]=row[key]
        source_hashes['force_law_parameters_file']=hashlib.sha256(parameter_path.read_bytes()).hexdigest()
    limits=np.radians(cfg.get('knee_training_limits_deg',[-120.,0.]))
    if len(limits)!=2 or not limits[0]<limits[1] or limits[1]>0.:raise ValueError('Knee limits must exclude hyperextension (positive angle)')
    for side in ('r','l'):
        j=m.joint('knee_angle_'+side);m.jnt_limited[j.id]=True;m.jnt_range[j.id]=limits
        # A protective bumper engages before neutral; do not clip qpos/qvel.
        m.jnt_margin[j.id]=np.radians(2.)
        m.jnt_solref[j.id]=[.004,1.]
        m.jnt_solimp[j.id]=[.999,.9999,.001,.5,2.]
    d=mujoco.MjData(m);mujoco.mj_forward(m,d)
    # Restrict only out-of-plane coordinates. Sagittal leg motion stays free.
    restriction=cfg.get('restriction',0.)
    for name in ('pelvis_list','pelvis_rotation','hip_adduction_r','hip_adduction_l','hip_rotation_r','hip_rotation_l','subtalar_angle_r','subtalar_angle_l','lumbar_bending','lumbar_rotation'):
        j=m.joint(name);m.jnt_stiffness[j.id]+=restriction*800.;m.dof_damping[j.dofadr[0]]+=restriction*40.
    for axis in ('tx','ty','tz'):
        j=m.joint('pelvis_'+axis);vertical=abs(d.xaxis[j.id,2])>.8
        if vertical:
            m.jnt_stiffness[j.id]*=cfg.get('vertical_stiffness_scale',1.)
            m.dof_damping[j.dofadr[0]]*=np.sqrt(cfg.get('vertical_stiffness_scale',1.))*cfg.get('vertical_damping_multiplier',1.)
            if cfg.get('force_controlled_support',False):
                m.jnt_stiffness[j.id]=0.;m.dof_damping[j.dofadr[0]]=0.
        elif abs(d.xaxis[j.id,1])>.8:
            scale=cfg.get('lateral_stiffness_scale',1.);m.jnt_stiffness[j.id]*=scale;m.dof_damping[j.dofadr[0]]*=np.sqrt(scale)
    return m
R.apply_harness=harness

legacy_standing_solver=R.solve_standing_activations
def standing_solver(model,data,Fmax,preload=True):
    if cfg.get('standing_solver')=='contact_symmetric' and stage>=3:
        from physics_fidelity.contact_standing_solver import solve_contact_standing_activations
        activation,diagnostics=solve_contact_standing_activations(model,data,Fmax,preload=False,bilateral=True,support_fraction=cfg.get('support_fraction',0.),return_diagnostics=True)
        capture['standing_solver_diagnostics']=diagnostics
        source_hashes['contact_standing_solver.py']=hashlib.sha256((S/'physics_fidelity/contact_standing_solver.py').read_bytes()).hexdigest()
        return activation
    if cfg.get('standing_solver') not in ('coupled_symmetric','contact_symmetric'):return legacy_standing_solver(model,data,Fmax,preload=preload)
    from physics_fidelity.standing_solver import solve_standing_activations
    if cfg.get('support_fraction',0.) and not torso_stage:data.xfrc_applied[model.body('pelvis').id,2]=cfg['support_fraction']*model.body_mass.sum()*9.81
    activation,diagnostics=solve_standing_activations(model,data,Fmax,preload=False,bilateral=True,return_diagnostics=True)
    capture['standing_solver_diagnostics']=diagnostics
    return activation
R.solve_standing_activations=standing_solver
def build(acts,dt,interleg):
    options=dict(use_timing_afferents=False if stage==1 else cfg.get('timing_afferents',True),axis_feedback=0. if stage==1 else cfg.get('axis_feedback',0.),balance=None if stage==1 else cfg.get('balance'),weights_directory=cfg.get('weights_directory',str(H/'runs/fitted')),timing_scale=cfg.get('timing_scale',1.),reciprocal_gain=cfg.get('reciprocal_gain',0.),commissural_gain=0. if stage==1 else cfg.get('commissural_gain',0.),biarticular_pair_gain=cfg.get('biarticular_pair_gain',0.))
    if cfg.get('backend','sparse')not in ('sparse','native','compact'):raise ValueError('Unknown neural backend')
    if 'hip_abduction_goal' in cfg:options['hip_abduction_goal']=cfg['hip_abduction_goal']
    options['cross_contact_gain']=cfg.get('cross_contact_gain',0.)
    options['commissural_e_gain']=0. if stage==1 else cfg.get('commissural_e_gain',0.)
    options['ipsilateral_heel_reset_gain']=0. if stage==1 else cfg.get('ipsilateral_heel_reset_gain',0.)
    options['bilateral_midline_drive']=cfg.get('bilateral_midline_drive',False)
    options['learn_reciprocal']=cfg.get('learn_reciprocal',False)
    # Inherited W2L sensory-to-central paths, when a candidate switches them on (strengths are tuned per trial).
    for key in ('central_afferent','contact_paths','biartic'):
        if cfg.get(key):options[key]=cfg[key]
    # Select the opt-in implementation before install() builds mutable edge
    # caches. Keep the provenance-locked controller.py and old profiles intact.
    original_sparse_constructor=C.SparsePairwiseForward
    if cfg.get('backend')=='compact':
        from compact_pairwise_eval import CompactPairwiseForward
        C.SparsePairwiseForward=CompactPairwiseForward
    try:n=C.build(acts,dt=dt,options=options)
    finally:C.SparsePairwiseForward=original_sparse_constructor
    trace_indices=np.array([n.idx[cell] for cell in trace_cells],dtype=int)
    C.P.G['contact_onset']=cfg.get('contact_onset',0.)
    if cfg.get('backend','sparse')=='native':n.compiled.forward=n.compiled.c.forward
    capture['neural_step_wall_s']=0.
    n.ff_gain*=cfg.get('motor_scale',1.);n.reflex_gain*=cfg.get('reflex_scale',1.) if stage!=1 else 0.
    for i in n.pf_edges:
        act=n.names[n.compiled.post[i]][3:];info=n.muscles[act]
        n.ff_gain[i]*=cfg.get('motor_scales',{}).get(info.groups[0]+'_'+info.side,1.)
    if stage==5:
        for i,(pre,post) in enumerate(zip(n.compiled.pre,n.compiled.post)):
            if n.names[post].startswith('PF_') and n.names[pre].startswith(('HEEL_','TOEDF_')):
                n.compiled.gmax[i]=n.original_g[i]*cfg.get('contact_pf_scale',0.)
    if cfg.get('suppress_inherited_posture_mn',False):
        c=n.compiled
        ids=np.array([i for i in n.stand_edges if n.names[c.pre[i]]=='POSTURE' and n.names[c.post[i]].startswith('MN_')],dtype=int)
        n.original_g[ids]=0.;c.gmax[ids]=0.;n.sync()
        capture['inherited_posture_mn_mask']=dict(edges=len(ids),source='POSTURE',targets='MN_',owner='original_g; subsequent command updates retain zeros',preserved='Direct POST_<act> inputs and POSTURE-to-RG paths')
    integrated_check=None
    if cfg.get('integrated_fsa_profile'):
        from fsa_design_20261101 import integrated_hunt_design as integrated
        integrated_profile=integrated.load_profile(cfg['integrated_fsa_profile'])
        if integrated_profile['parameter_checkpoint'] is not None and (cfg.get('motor_scale',1.)!=1. or cfg.get('reflex_scale',1.)!=1. or cfg.get('motor_scales')):
            raise ValueError('Explicit integrated gain checkpoint conflicts with additional caller gain scales; serialize the intended fitted gains instead')
        capture['integrated_fsa_design']=integrated.apply_to_network(n,integrated_profile,protocol_stage=stage)
        integrated_check=integrated.verify
    if cfg.get('renshaw_autogenic_profile'):
        if not cfg.get('integrated_fsa_profile'):
            raise ValueError('The named RC candidate requires its reviewed integrated Hunt source')
        from fsa_design_20261101 import renshaw_autogenic_design as renshaw
        rc_path=Path(cfg['renshaw_autogenic_profile']).resolve()
        rc_proof=renshaw.install(n,renshaw.load_profile(rc_path))
        rc_helper=Path(renshaw.__file__).resolve()
        source_hashes['renshaw_autogenic_design.py']=hashlib.sha256(rc_helper.read_bytes()).hexdigest()
        source_hashes['renshaw_autogenic_profile']=hashlib.sha256(rc_path.read_bytes()).hexdigest()
        capture['renshaw_autogenic_design']={**rc_proof,'profile_file':str(rc_path),'profile_file_sha256':source_hashes['renshaw_autogenic_profile'],'helper_file':str(rc_helper),'helper_file_sha256':source_hashes['renshaw_autogenic_design.py']}
    if cfg.get('biartic'):
        # Settings of the biarticular pattern-formation cells, applied after every fitted profile.
        from biartic_layers import apply_settings
        capture['biartic']=apply_settings(n,cfg['biartic'])
    native_step=n.step
    event_state=dict(loaded=np.zeros(2,dtype=bool),unloaded_s=np.zeros(2),trace=np.zeros(2),whole_unloaded_s=np.zeros(2))
    if cfg.get('diagnose_swing',False):
        from swing_diagnostics import SwingDiagnostics
        n.swing_diagnostics=SwingDiagnostics(n)
    if cfg.get('motor_teacher'):
        from motor_teacher import MotorTeacher
        n.motor_teacher=MotorTeacher(n,cfg['motor_teacher'])
    def advance(u):
        global count
        tonic=float(cfg.get('rg_tonic_current',0.)) if stage!=3 else 0.
        for side in ('r','l'):
            u[n.ports['HUNT_INIT_E_'+side]]=tonic+(2. if side=='r' and count<50 and stage!=3 else 0.)
            u[n.ports['HUNT_INIT_F_'+side]]=tonic+(2. if side=='l' and count<50 and stage!=3 else 0.)
        # Optional single command-onset initialization; never a stride clock.
        if 2.<=count*dt<2.2 and cfg.get('walk_kick',0.)>0.:
            u[n.ports['HUNT_INIT_E_r']]=cfg['walk_kick'];u[n.ports['HUNT_INIT_F_l']]=cfg['walk_kick']
        m,d=n.live;pb=m.body('pelvis').id
        if regional_log is not None:
            if not hasattr(n,'regional_sensor'):
                from regional_contacts import RegionalContacts
                n.regional_sensor=RegionalContacts(m,cfg.get('foot_region_split',.5))
            regional=n.regional_sensor.sample(d);bw=float(m.body_mass.sum()*9.81)
            for si,side in enumerate(('r','l')):
                u[n.ports['HEEL_c_'+side]]=C.P.G['heel_rge']*min(regional[si,0]/(.35*bw),1.5)
                u[n.ports['TOE_c_'+side]]=C.P.G['toe_rge']*min(regional[si,1]/(.50*bw),1.5)
                u[n.ports['LOAD_c_'+side]]=C.P.G['ib_rge']*min(regional[si].sum()/(.60*bw),1.5)
            if count<len(regional_log):regional_log[count]=regional.ravel()
        if event_log is not None:
            # Existing HEEL ports carry each foot's normal force once; only
            # the legacy heel+toe total doubles it. Decode before replacing
            # the tonic proxy with a measured loading-event afferent current.
            scale=float(C.P.G['heel_rge'])
            if scale<=0.:raise ValueError('A positive heel sensor scale is required to decode measured foot load')
            ports=np.array([n.ports['HEEL_c_'+s] for s in ('r','l')])
            load=np.maximum(u[ports],0.)/scale*.35
            whole_load=regional.sum(axis=1)/bw if regional_log is not None else load
            if not hasattr(n,'heel_encoder'):
                from contact_events import HeelStrikeEncoder
                n.heel_encoder=HeelStrikeEncoder(dt,cfg.get('cross_contact_event_min_swing_s',.08),cfg.get('cross_contact_event_decay_s',.15),cfg.get('heel_strike_capture_window_s',.05),cfg.get('cross_contact_event_require_foot_unload',True))
            u[ports]=event_amplitude*n.heel_encoder.step(load,whole_load)
            if count<len(event_log):event_log[count]=np.r_[load,u[ports]]
        if not hasattr(n,'harness_reference'):n.harness_reference=m.qpos_spring.copy()
        elapsed=max(0.,count*dt-cfg.get('harness_motion_start_s',4.))
        travel=cfg.get('harness_forward_speed',0.)*(elapsed-1.+np.exp(-elapsed))
        lowering=cfg.get('harness_lowering_m',0.)*np.clip((count*dt-cfg.get('harness_lowering_start_s',2.))/cfg.get('harness_lowering_duration_s',4.),0.,1.)
        vertical_offset=cfg.get('harness_vertical_offset_m',0.)
        if travel or lowering or vertical_offset:
            displacement=np.array([travel,0.,lowering+vertical_offset])
            for axis in ('tx','ty','tz'):
                j=m.joint('pelvis_'+axis);ad=j.qposadr[0]
                m.qpos_spring[ad]=n.harness_reference[ad]+float(d.xaxis[j.id]@displacement)
        # A finite, explicitly declared 100 ms pelvis impulse, never a phase clock.
        d.xfrc_applied[pb,0]=cfg.get('push_N',0.) if cfg.get('push_time',7.)<=count*dt<cfg.get('push_time',7.)+.1 else 0.
        d.xfrc_applied[pb,1]=cfg.get('lateral_push_N',0.) if cfg.get('push_time',7.)<=count*dt<cfg.get('push_time',7.)+.1 else 0.
        d.xfrc_applied[pb,2]=0. if torso_stage else cfg.get('support_fraction',0.)*m.body_mass.sum()*9.81
        if cfg.get('suppress_inherited_posture',False):
            u[n.ports['POSTURE']]=0.
        step_start=time.perf_counter();native_step(u);capture['neural_step_wall_s']+=time.perf_counter()-step_start
        if integrated_check is not None:integrated_check(n,full=(count%32==0),require_bound_PT=bool(stage!=1 and cfg.get('balance')))
        if hasattr(n,'swing_diagnostics'):n.swing_diagnostics.sample(count*dt)
        if hasattr(n,'motor_teacher'):n.motor_teacher.update(count*dt)
        if len(trace_indices) and count<len(cell_log):cell_log[count]=n.compiled.V[trace_indices]
        if hasattr(n,'balance') and count<len(balance_log):balance_log[count]=np.r_[n.balance.last_task,n.balance.last_command]
        support=0.;wrench=np.zeros(6)
        for axis in ('tx','ty','tz'):
            j=m.joint('pelvis_'+axis);ad=j.qposadr[0];vd=j.dofadr[0]
            scalar=-m.jnt_stiffness[j.id]*(d.qpos[ad]-m.qpos_spring[ad])-m.dof_damping[vd]*d.qvel[vd]
            wrench[:3]+=scalar*d.xaxis[j.id]
        support=wrench[2]
        for name in ('pelvis_tilt','pelvis_list','pelvis_rotation'):
            j=m.joint(name);ad=j.qposadr[0];vd=j.dofadr[0]
            scalar=-m.jnt_stiffness[j.id]*(d.qpos[ad]-m.qpos_spring[ad])-m.dof_damping[vd]*d.qvel[vd]
            wrench[3:]+=scalar*d.xaxis[j.id]
        loads=np.zeros(2);grf=np.zeros((2,3));force=np.zeros(6)
        for ci in range(d.ncon):
            contact=d.contact[ci];g1,g2=contact.geom1,contact.geom2
            if m.geom_type[g1]!=mujoco.mjtGeom.mjGEOM_PLANE and m.geom_type[g2]!=mujoco.mjtGeom.mjGEOM_PLANE:continue
            body=m.geom_bodyid[g2 if m.geom_type[g1]==mujoco.mjtGeom.mjGEOM_PLANE else g1]
            while body:
                name=m.body(body).name
                if name in ('talus_r','calcn_r','toes_r','talus_l','calcn_l','toes_l'):
                    mujoco.mj_contactForce(m,d,ci,force)
                    side=0 if name.endswith('_r') else 1;world=contact.frame.reshape(3,3).T@force[:3]
                    if world[2]<0:world=-world
                    grf[side]+=world;loads[side]+=world[2];break
                body=m.body_parentid[body]
        explicit_vertical=d.xfrc_applied[pb,2]
        if torso_stage:
            wrench=d.xfrc_applied[m.body('torso').id].copy()
            explicit_vertical=wrench[2]
            support=0.
        if count<len(extra):extra[count]=[count*dt,support,explicit_vertical,np.mean(d.act**2),np.mean(d.ctrl**2),d.ncon,np.max(abs(n.compiled.V)),*loads,*wrench,*grf.ravel()]
        count+=1;return n.compiled.V
    n.step=advance;capture.update(network=n,neurons=len(n.compiled.V),inputs=len(n.inputs));return n
BN.build=build
args=['--eval','--drive','2.5']
if stage in (1,2):args+=['--no-ground']
if torso_stage:
    args+=['--torso-stage',str(stage),'--torso-support-scale',str(cfg.get('torso_guide_scale',1.)),
           '--torso-support-bw',str(cfg.get('torso_support_bw',1.))]
if stage==1:args+=['--no-afferents','--no-interleg']
if stage==3:args=['--stand-eval','8']
verification=None
verification_prep_intervals=0
previous_observer=R.VERIFICATION_POST_PHYSICS
if cfg.get('verification_capture'):
    from verification_capture import AlignedCapture
    def observe_verified_interval(model,data,network,step_index,logical_time_s,step_s,warmup):
        global verification,verification_prep_intervals
        if warmup:
            verification_prep_intervals+=1
            return # held-pose preparation is not a physical trajectory interval
        if verification is None:
            verification=AlignedCapture(model,network,int(cfg.get('verification_max_samples',20000)),
                frame='legacy_z_up',cells=cfg.get('verification_cells'),
                sample_phase='After accepted outer physics interval; warmup excluded. Neural input/start and force interval times retained separately.',
                voltage_label=cfg.get('verification_voltage_label','graded model membrane depolarization (mV; rest-relative)'),
                provenance=dict(configuration_file=str(path),configuration=cfg,source_hashes=source_hashes))
            verification.metadata['excluded_held_pose_intervals']=verification_prep_intervals
        verification.sample(data,state_time_s=logical_time_s+step_s,neural_time_s=logical_time_s+step_s,
            neural_input_time_s=logical_time_s,force_interval_start_s=logical_time_s,
            explicit_support_native=(data.xfrc_applied[model.body('torso').id,:3].copy() if torso_stage else
                                     np.array([0.,0.,cfg.get('support_fraction',0.)*model.body_mass.sum()*9.81])),
            sparse_current_backend=cfg.get('backend','sparse')if cfg.get('verification_sparse_currents',False)else None)
    R.VERIFICATION_POST_PHYSICS=observe_verified_interval
start=time.perf_counter()
try:
    metrics=R.main(args)
finally:
    R.VERIFICATION_POST_PHYSICS=previous_observer
    if verification is not None:
        verification.save(cfg['verification_capture'])
assessment=assess(str(out)+'.npz',metrics,5 if stage in (4,5) else stage)
assessment.update(assess_frontal(str(out)+'.npz'))
assessment['accepted']=bool(assessment['accepted'] and assessment['frontal_gate'])
n=capture.pop('network');m,d=n.live;BW=float(m.body_mass.sum()*9.81);late=extra[:count,0]>=5
if hasattr(n,'swing_diagnostics'):n.swing_diagnostics.save(str(out)+'.mechanics.npz')
z=np.load(str(out)+'.npz',allow_pickle=True);ct=extra[:count,7:9]/BW;window=(extra[:count,0]>=5)&(extra[:count,0]<13)
knee_max=np.array([max(float(np.max(z['qfull'][:count,m.joint('knee_angle_'+s).qposadr[0]])),float(d.qpos[m.joint('knee_angle_'+s).qposadr[0]])) for s in ('r','l')])
assessment['maximum_knee_extension_deg']=np.degrees(knee_max).tolist()
assessment['knee_extension_gate']=bool(np.all(knee_max<=0.))
assessment['accepted']=bool(assessment['accepted'] and assessment['knee_extension_gate'])
if torso_stage:
    torso_evidence=metrics['torso_support']
    from torso_support import trunk_gate
    assessment['trunk_support_gate']=trunk_gate(torso_evidence,float(cfg.get('torso_max_lumbar_excursion_deg',15.)))
    assessment['accepted'] &= assessment['trunk_support_gate']
    if cfg.get('lumbar_phase_teacher'):
        assessment['phase_teacher_motion_gate']=assessment['accepted']
        assessment['accepted']=False
late_window_available=bool(np.any(window))
if not np.any(window):window=extra[:count,0]>=0.
if not np.any(late):late=extra[:count,0]>=0.
measured=dict(mean_spring_support_bw=float(extra[:count][late,1].mean()/BW),explicit_support_bw=cfg.get('support_fraction',0.),
    mean_activation_squared=float(extra[:count][late,3].mean()),mean_excitation_squared=float(extra[:count][late,4].mean()),
    mean_foot_normal_bw=np.mean(ct[window],axis=0).tolist(),body_weight_N=BW,
    ground_enabled=stage>=3,contact_samples=int(np.count_nonzero(np.sum(ct[window],axis=1)>.1)))
measured.update(lateral_harness_rms_bw=float(np.sqrt(np.mean(extra[:count][window,10]**2))/BW),
    lateral_harness_peak_bw=float(np.max(abs(extra[:count][window,10]))/BW),
    harness_wrench_frame='Native world x anterior, y left, z superior. Anatomical right force = -world y. Torque is pelvis joint-restraint generalized torque projected on instantaneous axes; not a physical single attachment load cell.')
measured['horizontal_harness_rms_bw']=float(np.sqrt(np.mean(np.sum(extra[:count][window,9:11]**2,axis=1)))/BW)
measured['late_window_available']=late_window_available
if torso_stage:
    measured['torso_support']=torso_evidence
    measured['explicit_support_bw']=torso_evidence['mean_upward_support_bw']
    measured['harness_wrench_frame']='Torso-mounted support measured separately from legacy pelvis spring channels.'
# Independently count each physical contact once. The legacy runner contact
# logger assigns the same force to both heel and toe; its totals are doubled.
assessment['ground_load_verified']=bool(late_window_available and stage>=3 and np.mean(ct[window].sum(axis=1))>.2 and np.all(np.max(ct[window],axis=0)>.1))
ground_contacts=None;foot_clearance=None
if stage in (4,5):
    from ground_contact_check import check_samples
    ground_contacts=check_samples(extra[:count],BW)
    motion=assess(str(out)+'.npz',metrics,2)
    assessment['legacy_contact_gate']=assessment.get('contact_gate',False)
    assessment['measured_contact_gate']=ground_contacts['accepted']
    assessment['movement_gate']=motion['accepted']
    assessment['ground_tilt_gate']=bool(metrics.get('bal_tilt_max',float('inf'))<30.)
    assessment['accepted']=bool(motion['accepted'] and assessment['frontal_gate'] and assessment['ground_load_verified'] and ground_contacts['accepted'] and assessment['ground_tilt_gate'] and assessment['knee_extension_gate'])
    from foot_clearance_check import check_recording
    foot_clearance=check_recording(m,z,extra[:count],BW)
    assessment['force_movement_gates_without_clearance']=assessment['accepted']
    assessment['foot_clearance_gate']=foot_clearance['accepted']
    assessment['accepted']=bool(assessment['accepted'] and foot_clearance['accepted'])
result=dict(stage=stage,configuration=cfg,assessment=assessment,metrics=metrics,measured=measured,compiled=capture,
    wall_s=time.perf_counter()-start,trained_weights={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(cfg.get('weights_directory',H/'runs/fitted')).glob('*weights.json')},
    source_sha256=source_hashes,
    effort_scope='Dimensionless activation/excitation squared, not metabolic watts; only a secondary objective after movement gates.')
result['simulated_s']=count*.002
result['backend']=cfg.get('backend','sparse')
if hasattr(n,'motor_teacher'):
    result['teacher_diagnostic']=True;result['neural_curriculum_accepted']=False
    result['teacher_tracking']=n.motor_teacher.log
    result['assessment']['teacher_motion_gate']=result['assessment']['accepted'];result['assessment']['accepted']=False
    n.motor_teacher.save(str(out)+'.teacher_targets.npz')
if ground_contacts is not None:result['ground_contacts']=ground_contacts
if foot_clearance is not None:result['foot_clearance']=foot_clearance
if trace_cells:np.savez_compressed(str(out)+'.neurons.npz',t=extra[:count,0],voltage=cell_log[:count],cells=trace_cells)
if event_log is not None:
    np.savez_compressed(str(out)+'.contact_events.npz',t=extra[:count,0],signals=event_log[:count],columns=['right_load_bw','left_load_bw','right_event_current','left_event_current'])
    result['contact_event_scope']='Hindfoot loading event (with regional contacts), armed after >=80ms whole-foot unloading; heel 0.05/0.025BW hysteresis and50ms capture window. One decaying pulse per landing, not sustained contact reset or stride clock.'
    Path(str(out)+'.result.json').write_text(json.dumps(result,indent=2,default=float))
if regional_log is not None:
    np.savez_compressed(str(out)+'.regional_contacts.npz',t=extra[:count,0],force_N=regional_log[:count],columns=['right_hindfoot','right_forefoot','left_hindfoot','left_forefoot'])
    result['regional_contact_scope']='Actual ground-contact positions split between calcaneus/toe body origins; each normal force counted once. Event encoder, if enabled, receives hindfoot only.'
if hasattr(n,'balance'):
    result['balance_calibration']=n.balance.calibration
    np.savez_compressed(str(out)+'.balance.npz',t=extra[:count,0],state_and_command=balance_log[:count])
np.savez_compressed(str(out)+'.assistance.npz',samples=extra[:count],columns=['t','spring_support_N','explicit_support_N','activation_squared','excitation_squared','contacts','max_voltage','right_vertical_GRF_N','left_vertical_GRF_N','harness_Fx_N','harness_Fy_N','harness_Fz_N','harness_Mx_Nm','harness_My_Nm','harness_Mz_Nm','right_GRFx_N','right_GRFy_N','right_GRFz_N','left_GRFx_N','left_GRFy_N','left_GRFz_N'])
Path(str(out)+'.result.json').write_text(json.dumps(result,indent=2,default=float));print(json.dumps(result,default=float),flush=True)
if cfg.get('export_graph'):
    c=n.compiled;standing=c.gmax.copy();n.apply_weights(1.);walking=c.gmax.copy();c.gmax[:]=standing;n.sync()
    graph=dict(nodes=[dict(id='n'+str(i),label=n.names[i]) for i in range(len(c.V))],
        edges=[dict(source=int(pre),target=int(post),reversal=float(c.reversal[i]),standing=float(standing[i]),walking=float(walking[i]),inherited=float(n.original_g[i])) for i,(pre,post) in enumerate(zip(c.pre,c.post))],
        scope='Recorded end-state conductances and a separate gait-expression-gating projection at the same pose. The projection is not proof of walking.',inputs=n.inputs)
    Path(str(out)+'.graph.json').write_text(json.dumps(graph))
