function dbg_class()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
d.L0 = 0.16; d.tendon = 0.042;
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
[loc, meta] = fr_locForPass(C, cs, d, kin, 1);
fprintf('loc:\n'); disp(loc);
T1 = cs.passes{1}.T1(kin, cs.passes{1}.qStructs{5});
T2 = cs.passes{1}.T2(kin, cs.passes{1}.qStructs{5});
Ti = zeros(4, 4, 2, 2);
Ti(:, :, 1, 1) = T1; Ti(:, :, 2, 1) = T1;
Ti(:, :, 1, 2) = T2; Ti(:, :, 2, 2) = T2;
cfg = cs.txConfig;
cfg.sheaveCountPhysical = 1;
cfg.seriesSections = 1;
m = BiPam_pulley2_20261022('dbg', loc, [3 3], 20, Ti, d.L0, ...
    0.76 * d.L0, d.tendon, cs.fittingLength, C.pressure, 0, 0, 0, 1e4, cfg);
fprintf('grid %dx%d | mL %.4f | strain %.4f | F %.1f | Ft %.1f | deltaL %.4f | infeas %d | slack %d | actK %d\n', ...
    m.gridSize(), m.MuscleLength(1), m.strain_p(1), m.FsingleBPA(1), ...
    m.Ftendon(1), squeeze(m.deltaL(1, 1, :)), m.PulleyInfeasible(1), ...
    m.PulleySlack(1), m.ActiveCrossing);
fprintf('sCon %.5f | RefIndex %d | kSpr %.3g | wraps %d\n', ...
    m.sContraction(1), m.RefIndex(1), m.kSpr, m.Wraps);
fprintf('span1 %.4f span2 %.4f\n', m.span1(1), 0);
end
