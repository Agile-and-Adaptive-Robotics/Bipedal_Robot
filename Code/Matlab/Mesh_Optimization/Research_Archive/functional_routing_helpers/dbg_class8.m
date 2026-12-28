function dbg_class8()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
fprintf('cs.L0Seed %.4f cs.tendonSeed %.4f cs.fit %.4f | d.L0 %.4f d.tendon %.4f\n', ...
    cs.L0Seed, cs.tendonSeed, cs.fittingLength, d.L0, d.tendon);
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
fprintf('object rest %.4f kmax %.4f sHi %.5f\n', mech.rest, mech.kmax, ...
    mech.kmax / mech.rest * mech.rest);
fprintf('KMAXfrac %.3f sHi %.5f\n', mech.kmax / mech.rest, ...
    mech.kmax / mech.rest * mech.rest);
end
