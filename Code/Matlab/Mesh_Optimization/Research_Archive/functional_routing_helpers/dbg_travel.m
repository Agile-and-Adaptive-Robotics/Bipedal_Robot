function dbg_travel()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
m = mech.cell;
fprintf('PulleyTravel(:,1): '); fprintf('%.6f ', m.PulleyTravel(:, 1)); fprintf('\n');
fprintf('PulleyTravel(:,2): '); fprintf('%.6f ', m.PulleyTravel(:, 2)); fprintf('\n');
fprintf('sCon(:,1): '); fprintf('%.6f ', m.sContraction(:, 1)); fprintf('\n');
fprintf('deltaL(:,1,1): '); fprintf('%.6f ', squeeze(m.deltaL(:, 1, 1))); fprintf('\n');
fprintf('deltaL(:,2,1): '); fprintf('%.6f ', squeeze(m.deltaL(:, 2, 1))); fprintf('\n');
fprintf('gama(1:3): %.3e %.3e %.3e | kSpr %.3g\n', m.gama(1), m.gama(2), m.gama(3), m.kSpr);
fprintf('RefIndex: %s | actK %d\n', mat2str(m.RefIndex), m.ActiveCrossing);
end
