addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
if isfield(C, 'kinematics'); kin = C.kinematics; else; kin = fr_kinematics(C.osimStock); end
cases = fr_cases27(C, kin);
fprintf('%d cases\n', numel(cases));
disp(cblas(cases));
function s = cblas(cases)
s = strjoin({cases.name}, ',');
end
