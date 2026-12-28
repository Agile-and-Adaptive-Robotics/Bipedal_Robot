function dbg_class9()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
m = mech.cell;
fprintf('rest %.4f tendon %.4f\n', mech.rest, d.tendon);
fprintf('sCon : '); fprintf('%.6f ', m.sContraction(1:mech.nG)); fprintf('\n');
fprintf('slack: '); fprintf('%d ', m.PulleySlack(1:mech.nG)); fprintf('\n');
fprintf('theta0 refs: RefIndex = %s\n', mat2str(m.RefIndex));
fprintf('deltaL(:,1,1): '); fprintf('%.5f ', squeeze(m.deltaL(:, 1, 1))); fprintf('\n');
fprintf('Ftendon: '); fprintf('%.1f ', mech.Ftendon); fprintf('\n');
fprintf('travel : '); fprintf('%.5f ', mech.PulleyTravel); fprintf('\n');
end
