"""Generate packaging_v2/REGISTRATION.md from registration_report.json.

Deliverable document for task 1 (registration error report, human-readable
companion to the JSON of record). Run AFTER build_sdf.py.
"""
import json
from pathlib import Path

OUT = Path('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/'
           'Functional_Routing_20261027/campaign_20261103/packaging_v2')
rep = json.loads((OUT / 'registration_report.json').read_text())
e = rep['registration_errors_mm']
fb = rep['four_bar']

lines = []
A = lines.append
A('# Registration report — physical packaging obstacle model (task 1)')
A('')
A('JSON of record: `registration_report.json` (same folder). Built by')
A('`tmp/functional_routing_20261103/packaging_v2_build/build_sdf.py`')
A('(easteregg2, 2026-11-04).')
A('')
A('## Registration chain')
A('')
for m in rep['method']:
    A('- ' + m)
A('')
A('## Registration error table (mm)')
A('')
A('| anchor | error (mm) | definition |')
A('|---|---|---|')
A('| hip | %.2f | robot hip ball (CAD knob-pin anchor, MuJoCo `thigh_r` '
  'offset) vs OpenSim `hip_r` pelvis_offset; registration translation of '
  'record `treg = hipOS − hipR` |' % e['hip'])
A('| knee | %.2f | robot KB pin (four-bar knee-bottom pivot = `shank_r` '
  'origin) carried on the hip-aligned femur segment vs OpenSim knee center '
  'of record (the TIBIA BODY ORIGIN at neutral — gait2392 knee: rotation '
  'axis at the femur origin, knee-angle splines carry the tibia). '
  'Dominated by the segment-split difference (robot femur link longer, '
  'shank shorter); per-segment anchoring keeps each SDF piece correct |'
  % e['knee'])
ksr = e['knee_station_residual_over_sweep_mm']
A('| knee station over sweep | mean %.1f, max %.1f (%.1f @ −60°) | '
  'pose-dependent residual: robot four-bar KB pin vs OpenSim moving-pivot '
  'tibia origin at the same κ — the two knee KINEMATICS differ (splines vs '
  'four-bar). Inherent to CAD-mechanism + OpenSim-routing; quoted, not '
  'hidden |' % (ksr['mean'], ksr['max'], ksr['at_-60deg']))
A('| ankle station | %.2f | robot `foot_r` origin = mesh-derived distal '
  'tibia end center (`foot_geometry.py distal_center`), welded-foot '
  'station vs OpenSim `ankle_r` location; the robot has NO ankle pin in '
  'this build (welded foot) — a station error, not a joint error |'
  % e['ankle_station'])
A('')
A('## Cross-checks')
A('')
A('- Knee flexion axis: OpenSim knee flexion axis vs robot knee pin axis '
  'misalignment (abs): **%.3f deg**.' % rep['knee_axis_abs_misalign_deg'])
A('- Shank length: OpenSim **%.1f mm** (knee→ankle) vs robot KB→foot '
  '**%.1f mm**.' % (rep['shank_length_mm']['opensim'],
                    rep['shank_length_mm']['robot_KB_to_foot']))
A('- Four-bar: max closure residual **%.2e m**; knee coordinate of record '
  'κ = −(q_back + q_shank) (`robot_kinematics.py knee_pose`, verified to '
  '1.38e-9 m in dynamic_route_verification); chain composition '
  'cross-validated against MuJoCo `mj_kinematics` in the build (max KB-pin '
  'deviation 5.6e-17 m).' % fb['max_closure_residual_m'])
A('- Physical flexion at robot kneeAngle = 0: mesh-PCA **%.1f deg** '
  '(pin-based %.1f deg; CORRECTED_SCENE quoted 17.20 deg by its own axis '
  'definition) — the robot model zero carries physical flexion; the '
  'obstacle table uses the model convention κ_robot = κ_OpenSim (δ = 0).'
  % (fb['flexion_at_qpos0_deg'], fb['flexion_at_qpos0_pin_axes_deg']))
A('- OpenSim neutral composition validated against '
  '`geometry_20261103/extraction_robotbody.json` '
  'bodyTransformsInGround.neutral: max |dT| ≤ 2.1e-06 m.')
A('')
A('### Sparse-cloud cross-checks (OpenSim joint centers vs bone clouds, '
  'owning body frames)')
A('')
A('| check | distance (mm) |')
A('|---|---|')
for k, v in rep['cross_checks_cloud_mm'].items():
    A('| %s | %.2f |' % (k.replace('_', ' '), v))
A('')
A('These distances include cloud granularity (sparse surface samples) — '
  'ordering context, not clearance tolerances.')
A('')
A('## Cloud-only bodies and uncertainty bounds')
A('')
A('| body | frame | points | NN mean (mm) | NN median (mm) | NN max (mm) |')
A('|---|---|---|---|---|---|')
for name, c in rep['cloud_uncertainty'].items():
    A('| %s | %s | %d | %.1f | %.1f | %.2f |' %
      (name, c['frame'], c['n'], c['nn_mean_mm'], c['nn_median_mm'],
       c['nn_max_mm']))
A('')
A('Nearest-cloud distance OVERestimates the true surface distance by up '
  'to the local NN spacing → conservative for clearance. Cloud-only bodies '
  'are: Spine, Pelvis_R, Sacrum, Talus, Calcaneus, Toes (no robot CAD part '
  'in `ah001_cad_meshes`).')
A('')
A('## SDF coverage per body')
A('')
A('| body | triangles | grid | voxel (mm) | inside % | vertex |sdf| max '
  '(mm) | near-surface parity agreement |')
A('|---|---|---|---|---|---|---|')
for name, st in rep['sdf'].items():
    A('| %s | %d | %s | %.1f | %.1f | %.3f | %.3f |' %
      (name, st['tris'], '×'.join(str(d) for d in st['grid']),
       st['voxel_m'] * 1e3, st['inside_frac'] * 100,
       st['vertex_abs_max_mm'], st['near_surface_parity_agreement']))
A('')
A('SDF convention: meters, negative inside, clamped ±30 mm; queries '
  'outside a grid return +clamp (conservative). Trilinear interpolation '
  'in `fr_obstacles_v2.m`.')
A('')
A('## Usage rule')
A('')
A(rep['uncertainty_rule'])
A('')
A('## Limitations')
A('')
for l in rep['limitations']:
    A('- ' + l)
A('')
A('## Files')
A('')
A('- `sdf/sdf_<body>.mat` — pelvis, thigh_r, back_r, front_r, shank_r, '
  'foot_r (grid + chain + provenance + stats)')
A('- `sdf/cloud_<body>.mat` — Spine, Pelvis_R, Sacrum, Talus, Calcaneus, '
  'Toes (point sets + uncertainty)')
A('- `sdf/knee_table.mat` — κ → (q_back, q_shank, q_front), KB-pin track, '
  'flexion reconstruction, per-κ knee-station residual')
A('- loader/query: `campaign_20261103/fr_obstacles_v2.m`')
A('')
(OUT / 'REGISTRATION.md').write_text('\n'.join(lines), encoding='utf-8')
print('REGISTRATION.md written, %d lines' % len(lines))
