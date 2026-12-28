function dbg_class2()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
d.L0 = 0.16; d.tendon = 0.042;
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
[loc, ~] = fr_locForPass(C, cs, d, kin, 1);
T1 = cs.passes{1}.T1(kin, cs.passes{1}.qStructs{5});
T2 = cs.passes{1}.T2(kin, cs.passes{1}.qStructs{5});
Ti = zeros(4, 4, 2, 2);
Ti(:, :, 1, 1) = T1; Ti(:, :, 2, 1) = T1;
Ti(:, :, 1, 2) = T2; Ti(:, :, 2, 2) = T2;
cfg = cs.txConfig;
m = BiPam_pulley2_20261022('dbg', loc, [3 3], 20, Ti, d.L0, ...
    0.76 * d.L0, d.tendon, cs.fittingLength, C.pressure, 0, 0, 0, 1e4, cfg);
disp('MuscleLength:'); disp(m.MuscleLength);
disp('SegmentLengths cell (1,1):'); disp(squeeze(m.SegmentLengths(1, 1, :)));
disp('Location:'); disp(m.Location);
disp('T(:,:,1,1):'); disp(Ti(:, :, 1, 1));
fprintf('Funit(1,:): %s\n', mat2str(m.Funit(1, :), 3));
end
