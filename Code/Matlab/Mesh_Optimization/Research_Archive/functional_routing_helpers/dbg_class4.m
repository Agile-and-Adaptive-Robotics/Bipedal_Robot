function dbg_class4()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
d.L0 = 0.16; d.tendon = 0.042;
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
[locW, ~] = fr_locForPass(C, cs, d, kin, 1);
% rebuild exactly what fr_mechBuild passes
c2 = cs; c2.cross = cs.crossFor{1}; mask = cs.rowUse{1}; c2.nRows = sum(mask);
fitn = cs.fittingLength;
rest = d.L0; kmax = 0.76 * rest;
cfg = cs.txConfig;
G = cfg.gain(1);
nBPA = cfg.nPulleyBPA(1);
fprintf('G %d nBPA %d fitn %.4f rest %.4f kmax %.4f tendon %.4f\n', ...
    G, nBPA, fitn, rest, kmax, d.tendon);
for i = [1, 5]
    q = cs.passes{1}.qStructs{i};
    T1i = cs.passes{1}.T1(kin, q);
    T2i = cs.passes{1}.T2(kin, q);
    Ti = zeros(4, 4, 2, 2);
    Ti(:, :, 1, 1) = T1i; Ti(:, :, 2, 1) = T1i;
    Ti(:, :, 1, 2) = T2i; Ti(:, :, 2, 2) = T2i;
    m = BiPam_pulley2_20261022('dbg', locW, c2.cross, c2.diaNum, Ti, ...
        rest, kmax, d.tendon, fitn, C.pressure, 0, 0, 0, 1e4, cfg);
    fprintf('pose %d: mL %.4f strain %.4f F %.1f infeas %d slack %d sCon %.5f\n', ...
        i, m.MuscleLength(1, 1), m.strain_p(1), m.FsingleBPA(1), ...
        m.PulleyInfeasible(1), m.PulleySlack(1), m.sContraction(1, 1));
end
end
