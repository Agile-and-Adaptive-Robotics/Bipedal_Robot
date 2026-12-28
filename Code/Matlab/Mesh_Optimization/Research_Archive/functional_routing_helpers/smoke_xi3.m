addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
if isfield(C, 'kinematics'); kin = C.kinematics; else; kin = fr_kinematics(C.osimStock); end
cases = fr_cases27(C, kin);
names = {'psoas', 'vas_int'};
for k = 1:numel(names)
    sel = find(strcmp({cases.name}, names{k}));
    cs = cases(sel(1));
    fprintf('=== %s (xi3Mode %s) ===\n', cs.name, cs.xi3Mode);
    % COMPLIANT branch, serial, small budget - the run_0 crash guard check
    opts = struct('quiet', true, 'budget', 60, 'envelopes', {{}});
    [xb, rep, info] = fr_solveCase(C, cs, kin, 'compliant', opts);
    fprintf('compliant smoke: f %.3f violEff %.2e feasible %d | xi3Mode %s\n', ...
        info.fBest, rep.violation, rep.feasible, cs.xi3Mode);
end
fprintf('XI3 SMOKE PASS\n');
