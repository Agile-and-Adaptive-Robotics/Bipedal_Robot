addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases27(C, kin);
cs = cases(strcmp({cases.name}, 'vas_int')); cs = cs(1);
fprintf('defaults: dia %s nBPA %d fam %s g %d spread %.1f nX %d\n', cs.diaStr, cs.seed.nBPA, cs.txConfig.tackleFamily, max(cs.txConfig.gain), cs.bundleSpread, cs.nX);
[f, rep] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', struct('quiet', true));
fprintf('seed obj spread-default: f=%g\n', f);
% now with spread forced OFF to isolate
cs2 = cs; cs2.bundleSpread = 1.0;
[f2, rep2] = fr_objective(C, cs2, kin, cs2.xSeed, 'rigid', struct('quiet', true));
fprintf('seed obj spread=1.0: f=%g\n', f2);
% with spread 2.5 explicit
cs3 = cs; cs3.bundleSpread = 2.5;
[f3, ~] = fr_objective(C, cs3, kin, cs3.xSeed, 'rigid', struct('quiet', true));
fprintf('seed obj spread=2.5: f=%g\n', f3);
