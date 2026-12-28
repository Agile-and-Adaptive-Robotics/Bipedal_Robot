function dbg_class3()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
d.L0 = 0.16; d.tendon = 0.042;
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
ml = mech.cells{1}.MuscleLength;
fprintf('mL(1,1) %.4f | strain(1) %.4f | F(1) %.1f | Ft(1) %.1f\n', ...
    ml(1, 1), mech.strain_p(1), mech.FsingleBPA(1), mech.Ftendon(1));
fprintf('infeasFrac %.2f slackFrac %.2f | Fmax over grid %.1f N\n', ...
    mean(mech.PulleyInfeasible), mean(mech.PulleySlack), ...
    max(mech.FsingleBPA));
fprintf('strains: '); fprintf('%.3f ', mech.strain_p); fprintf('\n');
fprintf('forces : '); fprintf('%.0f ', mech.FsingleBPA); fprintf('\n');
end
