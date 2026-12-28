function dbg_class6()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);   % EXACT seed, no overrides
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
fprintf('sCon col1: '); fprintf('%.5f ', mech.cell.sContraction(1:mech.nG)); fprintf('\n');
fprintf('strain(1) %.4f F(1) %.1f infeasFrac %.2f slackFrac %.2f\n', ...
    mech.strain_p(1), mech.FsingleBPA(1), mean(mech.PulleyInfeasible), ...
    mean(mech.PulleySlack));
fprintf('dL per pose (crossing1): ');
fprintf('%.4f ', mech.deltaL(:, 1)); fprintf('\n');
fprintf('forces col1: '); fprintf('%.0f ', mech.FsingleBPA); fprintf('\n');
end
