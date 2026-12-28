addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
setenv('FR_TARGETS_SKIP', '1'); cln = onCleanup(@() setenv('FR_TARGETS_SKIP', ''));
fprintf('which fr_envelope: %s\n', which('fr_envelope'));
fprintf('which fr_obstacles: %s\n', which('fr_obstacles'));
env = struct('caseName', 'synthetic', 'groupMapId', -1, 'exitRow', 2, ...
    'strainAtPose', [0.1], 'capsules', {{}}, 'spheres', {{}});
cap = struct('p1', [0 0 0], 'p2', [0 0 0.3], 'r', 0.013, 'branch', 1, 'kind', 'bpa_sleeve');
env.capsules{1} = cap;
sph = struct('p', [0 0 0], 'r', 0.013, 'what', {'fitting_origin'}, 'kind', {'rigid_fitting'});
env.spheres{1} = sph;
csFake = struct('diaStr', '20', 'cross', [2 2], 'obstacleBones', {{}});
loc = [0.02 0 0.15];   % one used row, 20 mm off the axis at mid-span
obs = fr_obstacles(C, csFake, loc, {'pelvis'}, [], {struct()}, {env});
fprintf('synthetic: rigid %.3f mm | depthNorm %.3f maxMm %.2f\n', ...
    obs.rigidMargin * 1000, obs.corridorDepthNorm, obs.corridorMaxMm);
