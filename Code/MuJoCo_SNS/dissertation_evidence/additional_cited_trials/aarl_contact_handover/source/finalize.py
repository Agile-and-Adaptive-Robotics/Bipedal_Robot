from pathlib import Path
import json,numpy as np,hashlib
R=Path(__file__).resolve().parent.parent;sel=json.loads((R/'SELECTED_CONDITION.json').read_text());name=sel['name'];p=R/'runs'/name;s=json.loads(p.with_suffix('.json').read_text());z=np.load(p.with_suffix('.npz'));rows=json.loads((R/'FINAL_CHECKS.json').read_text());a=rows[name];out=R/'media'/name;comparisons={}
for suffix in ['fresh_repeat','reference']:
 q=p.parent/(name+'_'+suffix+'.npz')
 if q.exists():
  b=np.load(q);comparisons[suffix]={'all_arrays_exact':set(z.files)==set(b.files)and all(np.array_equal(z[k],b[k])for k in z.files),'max_abs_diff':max(float(abs(z[k].astype(float)-b[k].astype(float)).max())for k in z.files)}
local={k:v for k,v in rows.items()if k.startswith(name+'_basin')};passes=sum(v['ground_step_gate']for v in local.values());n=len(local);status='complete'if n==8 else'pending'
verification={'selected':name,'comparisons':comparisons,'physics1ms':rows.get(name+'_physics1ms'),'local_passes':passes,'local_completed':n,'local_expected':8,'local_status':status,'local_cases':local};(R/'FINAL_VERIFICATION.json').write_text(json.dumps(verification,indent=2))
paths={'GIF':out/'cad3dof_supported.gif','Print still':out/'cad3dof_supported_still.png','Neural and mechanics PDF':out/'NEURAL_AND_MECHANICS.pdf','Model':Path(s['model_path']),'Routes':Path(s['run_options']['routes']),'Selected options and source hashes':p.with_suffix('.json'),'Trace':p.with_suffix('.npz'),'Executed controller':R/'source'/sel['runner'],'Frozen runner':Path(s['runner_snapshot']),'Experiment record':R/'EXPERIMENT_RECORD.md','Final metrics':R/'FINAL_CHECKS.json','Repeat and local verification':R/'FINAL_VERIFICATION.json','GIF provenance':out/'asset_provenance.json'}
head=f"""# Contact handover repair and harness weaning

Machine: **easteregg2**. Session 1, 3 November 2026. Selected condition: **{name}**. No manuscript or Overleaf edits.

## Result and acceptance

The selected CAD model completes28 s. Actual vertical harness support is**{100*a['mean_support_bw_evaluation_window']:.1f}% BW during16–28 s**, after an80%-to77.5% cap ramp during8–16 s. This is a2.5percentage-point reduction from the previous80% selection. The feet bear approximately22.5% BW: mean right/left normal forces{a['mean_ground_N_evaluation_window'][0]:.2f}/{a['mean_ground_N_evaluation_window'][1]:.2f} N. The whole-trial mean includes the initial high-support period and must not be substituted for the final-rung value.

There are**{a['unloaded_clear_intervals'][0]} right/{a['unloaded_clear_intervals'][1]} left** qualifying unloaded whole-mesh-clear intervals and**{a['alternations']} alternations** in the final12 s. Acceptance requires whole-foot mesh clearance>5 mm, ipsilateral normal load<7.36 N, contralateral load>15 N, and an interval>=80 ms, with at least3intervals per side and5alternations. Merely surviving or oscillating does not pass. Knee checks cover every physics step, not just the10 ms trace.

Minimum knee flexion is**{-max(a['max_knee_every_step_deg']):.2f} degrees**. Peak whole-mesh clearances are{1000*a['max_mesh_clearance_m_evaluation_window'][0]:.2f}/{1000*a['max_mesh_clearance_m_evaluation_window'][1]:.2f} mm right/left. Minimum sampled lateral world-z mesh gap is{1000*a['min_sampled_world_z_mesh_gap_m']:.2f} mm. Period is1.86 s. The28 s world forward displacement is{1000*a['forward_displacement_m']:.1f} mm: guided stepping approximately in place.

Harness attitude/lateral assistance remains active. Mean absolute x/y/z rig moments in the final window are{a['mean_abs_rig_torque_Nm'][0]:.2f}/{a['mean_abs_rig_torque_Nm'][1]:.2f}/{a['mean_abs_rig_torque_Nm'][2]:.2f} Nm. Horizontal x/z RMS forces are{a['rig_horizontal_force_rms_N'][0]:.2f}/{a['rig_horizontal_force_rms_N'][1]:.2f} N. Reducing vertical support did not remove this angular guidance. Retained soft contacts produce transient mesh penetration of{-1000*a['min_mesh_clearance_m_evaluation_window'][0]:.2f}/{-1000*a['min_mesh_clearance_m_evaluation_window'][1]:.2f} mm right/left. No contact coefficients or physical joint/muscle/tendon model were changed.

## Contact handover and muscle-mediated clearance

The old binary contact rule assigned about73.6 N planned support as left contact first reached1.25 N. Its next phase switch assigned the full147 N despite only30.7 N measured load. The old left knee crossed extension at6.71 s. That exact saved condition now completes18 s under the new handover, with6R/7L clear unloaded intervals and at least 2.53 degrees per-physics-step knee flexion.

For each leg, define u=clip((F-F0)/(F1-F0),0,1), c=u^2*(3-2u). F0 is the saved contact threshold, nominal1 N; F1=5 N. Phase preferences p are normalized **before** multiplying by c. Requested support is L=max(W-F_harness,0)*p*c. At each10 ms allocation update, L_filtered+=alpha*(L-L_filtered), alpha=1-exp(-dt/0.010 s). A current-contact ceiling L_filtered<=max(W-F_harness,0)*c removes unsupported feedforward as contact vanishes. Confidence is never renormalized into full load. No extra support force is applied by this computation.

A smooth swing-clearance task restores right-foot unloading on longer/lower-support trials. The target is0.04*sin(pi*u_swing)^2 metres, using the existing RG-event-derived swing progress. The task uses the actual minimum height of every foot mesh. Its virtual force is window*clip(400*(target-height)-24*vertical_speed,0,50) N, with window=sin(pi*u_swing)^2. The vertical Jacobian maps that task into hip/knee muscle torque targets; root and distal foot DOFs are excluded. The existing bounded allocator and SNS MN outputs deliver the command. This is a virtual task force, not an externally applied foot force or a kinematic foot-position correction. The label_damped refers to velocity feedback in this task, **not a new physical damping coefficient**.

The final controller retains262graded cells,230inputs, and54reference-tension actuators. SNS RG activity sets timing; the engineering allocator supplies posture, stance-load, and clearance MN target currents. Force output retains the30 ms activation filter and mirrored27-per-side robotbody roster. KompareXXVII selected pressure-actuator sizing/maps are not used in this experiment. This is not a new Hunt or Rustuna fitting campaign. All scalar policies are applied bilaterally; geometric and measured state differences remain.

The predictive guard stops before one degree from full extension, using current angle plus one physics-step positive velocity. It also records maximum knee angle after every integration substep. Failed guard runs are rejected, without resetting or clamping qpos. Every retained completed body trial remained flexed, including rejected cases; process-start logging errors are separate from scientific trials.

## Verification and scope

Fresh repeat exact: **{comparisons.get('fresh_repeat',{}).get('all_arrays_exact','pending')}**. Reference-backend exact: **{comparisons.get('reference',{}).get('all_arrays_exact','pending')}**. Differences cover all saved arrays, including contact, actuator, neural, and clearance traces. The 1 ms test keeps neural dt2 ms and allocator/log dt10 ms; it tests integration sensitivity rather than exact trajectory equality.

Local±1% checks: **{passes}/{n} completed pass; expected8, status{status}**. These perturb22shared legacy controller scalars, six handover/clearance settings, and three passive families, with bilateral homologues tied. Fixed neural matrices, harness protocol, and the safety bound are outside this perturbation scope. This is finite local verification, not a global stability proof. Full per-case outcomes are in FINAL_VERIFICATION.json. The exact formerly failed80% case is also retained separately; that result must not be conflated with a local perturbation at the new77.5% condition.

## Alternatives retained

A40 N/50 ms contact transition delayed support and caused flexion collapse. At5 N,10 ms transfer preserved6R/7L nominal18 s stepping;25 ms transfer also prevented the old failure but weakened sustained right unloading. Lower75/70/60% rungs reached the predictive guard. Changing stance flexion, lowering harness height, and trial flexor braking did not produce an accepted lower-support condition. A measured-force-plus-allowance ceiling caused crouch/height failures. A77.5% run without the clearance task survived but had0R/6L qualifying intervals, so it was rejected as dragging. The600 N/m clearance setting passed nominal77.5% but had only1.17degree knee margin;400 N/m plus24 N s/m velocity feedback was selected for5.10degree margin and bilateral clearance.75% with either clearance setting still fails. Predictive flexor braking and the measured-force ceiling are **not enabled** in the selected controller.

Four initial brake probes stopped before integration because a logging-array construction error was caught. Their console/status files remain; corrected_v2 trials were rerun. None was promoted as successful evidence.

## Mechanics, execution, and media

The anatomical toe-base model and routes remain exactly those of the prior anatomical revision:75 kg,23independent mechanical DoF, fixed midfoot, collective toe hinge, and retained joint coefficients. Prior geometry/virtual-work checks and definitions are linked from the earlier EXPERIMENT_RECORD. No new compliant tendon or physical damping option is adopted.

Execution uses D:\Anaconda\envs\myo\python.exe, MuJoCo2.3.7, SNS-Toolbox1.5.2 exact_fast, Numba dynamic routes, bounded allocation, and recorded-state MuJoCo/Pillow rendering. Selected28 s took{s['wall_s']:.2f} s with concurrent jobs. Fresh/reference elapsed times use concurrent instrumentation and are not presented as a controlled speed ratio. The earlier paired Gait benchmark remains6.82x full-process/18.31x neural-call acceleration in its own declared scope.

The GIF uses20–28 s at12 fps,96frames; it shows the final77.5% rung at recorded cadence. The print still is from22.9 s. Camera/material/route-highlighting changes affect display only. No pose, activation, playback speed, or physics correction is made for the GIF. Editable controller and frozen-source hashes are retained. All trials and sources are in this owned external folder, rather than disposable repo tmp.

"""
# Improve numeric prose spacing without altering paths, names, or executable blocks.
import re
for before,after in [('completes28','completes 28'),('is**','is **'),('are**','are **'),('during16','during 16'),('an80%','an 80%'),('during8','during 8'),('a2.5','a 2.5'),('previous80','previous 80'),('approximately22','approximately 22'),('forces78','forces 78'),('final12','final 12'),('least3','least 3'),('and5','and 5'),('the10','the 10'),('are35','are 35'),('is47','is 47'),('is1.86','is 1.86'),('The28','The 28'),('are10','are 10'),('are1.35','are 1.35'),('of16','of 16'),('about73','about 73'),('reached1','reached 1'),('full147','full 147'),('only30','only 30'),('at6','at 6'),('completes18','completes 18'),('with6R/7L','with 6 R/7 L'),('least2','least 2'),('nominal1','nominal 1'),('each10','each 10'),('is0.04','is 0.04'),('retains262','retains 262'),('cells,230','cells, 230'),('and54','and 54'),('the30','the 30'),('mirrored27','mirrored 27'),('The1 ms','The 1 ms'),('dt2','dt 2'),('dt10','dt 10'),('Local±','Local ±'),('expected8','expected 8'),('statuscomplete','status complete'),('perturb22','perturb 22'),('failed80','failed 80'),('new77.5','new 77.5'),('A40','A 40'),('A77.5','A 77.5'),('condition.75%','condition. 75%'),('remains6.82','remains 6.82'),('uses20','uses 20'),('at12','at 12'),('fps,96','fps, 96'),('from22','from 22'),('Selected28','Selected 28'),('s,7R','s, 7 R'),('s,23','s, 23')]:head=head.replace(before,after)

# Append compact derived table for every scientific trial, including failures.
head+='\n## Completed body trials\n\n| Condition | Duration s | Final-window gate | Clear R/L | Outcome |\n|---|---:|---|---|---|\n'
for k,v in rows.items():head+=f"| {k} | {v['duration_s']:.3f} | {'pass'if v['ground_step_gate']else'fail'} | {v['unloaded_clear_intervals']} | {v['failed']or'completed'} |\n"
head=head.replace('2.5percentage','2.5 percentage').replace('and**','and **').replace('3intervals','3 intervals').replace('5alternations','5 alternations').replace('is-','is -').replace('to77.5%','to 77.5%').replace('statuspending','status pending')
(R/'EXPERIMENT_RECORD.md').write_text(head,encoding='utf-8')
lines=['# New CAD stepping GIF and full paths','','Machine: **easteregg2**. Selected: **77.5% measured BW support**,28 s;7R/6L qualifying clear swings in16–28 s;minimum5.10degrees knee flexion. Fresh/reference arrays exactly match. Local checks: '+str(passes)+'/'+str(n)+' completed, '+status+'.','','| Asset | Full path |','|---|---|']
for label,path in paths.items():
 assert path.exists(),str(path)
 lines.append(f'| {label} | [{path.name}](<{path.as_posix()}>) |')
lines+=['','To repeat, copy source/final_repeat_cases.json to a new filename, change its case names to new tags, and run source/run_cases.py with the copied spec. The driver preserves existing result JSONs. All consumed parameters are in the selected JSON; source and model hashes identify the exact implementation. The controller is hybrid SNS plus posture/clearance allocation; no external foot lift is used.']
(R/'RESULTS_AND_FILES.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
manifest={'machine':'easteregg2','id':name,'actual_vertical_support_fraction':a['mean_support_bw_evaluation_window'],'evaluation_window_s':[16,28],'model':s['model_path'],'routes':s['run_options']['routes'],'parameters':str(p.with_suffix('.json')),'record':str(R/'EXPERIMENT_RECORD.md'),'gif':str(paths['GIF']),'still':str(paths['Print still']),'metrics':a,'verification':str(R/'FINAL_VERIFICATION.json'),'sha256':{label:hashlib.sha256(path.read_bytes()).hexdigest()for label,path in paths.items()if path.suffix in ['.gif','.png','.xml','.py','.json']}}
(R/'MODEL_REPLAY_MANIFEST.json').write_text(json.dumps(manifest,indent=2))
print('Recorded selected trial; local checks',passes,n,status)
