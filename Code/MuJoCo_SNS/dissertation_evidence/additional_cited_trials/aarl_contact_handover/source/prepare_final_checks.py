from pathlib import Path
import json,sys,random
R=Path(__file__).resolve().parent.parent
name=sys.argv[1];s=json.loads((R/'runs'/(name+'.json')).read_text());source=str(R/'runs'/(name+'.json'));cases=[]
runner=Path(s['source_hashes'] and next(p for p in s['source_hashes']if str(p).startswith(str(R/'source')))).name
for mode,over in [('fresh_repeat',{}),('reference',dict(backend='reference')),('physics1ms',dict(physics_substeps=2))]:
 cases.append(dict(name=name+'_'+mode,base=source,runner=runner,overrides=over))
(R/'source/final_repeat_cases.json').write_text(json.dumps(cases,indent=2))
B=Path(r'D:\Users\Ben Bolen\CAD3DOF_20261102\anatomical_revision\runs\validation80');basin=[]
newkeys=['contact_full_force','contact_transfer_tau','swing_clearance','swing_clearance_gain','swing_clearance_damping','swing_lift_limit']
for i in range(8):
 old=json.loads((B/('basin_%02d.options.json'%i)).read_text());o=s['run_options'];updates={k:o[k]*factor for k,factor in old['controller_factors'].items()};rng=random.Random(611300+i);updates.update({k:o[k]*rng.uniform(.99,1.01)for k in newkeys if k in o});updates['model']=old['run_options']['model']
 basin.append(dict(name=name+'_basin%02d'%i,base=source,runner=runner,overrides=updates))
(R/'source/final_basin_cases.json').write_text(json.dumps(basin,indent=2))
(R/'SELECTED_CONDITION.json').write_text(json.dumps({'source':source,'name':name,'runner':runner,'new_perturbation_keys':newkeys,'scope':'22 shared legacy controller settings, six handover/clearance settings, three passive families; fixed neural matrices, harness protocol and safety margin'},indent=2))
print('Prepared final source, exact repeats,1ms sensitivity,8 local cases for',name)
