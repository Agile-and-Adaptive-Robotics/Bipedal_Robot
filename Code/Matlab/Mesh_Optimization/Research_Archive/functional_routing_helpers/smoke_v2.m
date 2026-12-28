% Serial smoke of the corrected machinery: two cases, seed design, rigid.
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
if isfield(C, 'kinematics'); kin = C.kinematics; else; kin = fr_kinematics(C.osimStock); end
cases = fr_cases27(C, kin);
names = {'psoas', 'vas_int'};
for k = 1:numel(names)
    sel = find(strcmp({cases.name}, names{k}));
    if isempty(sel); error('no case %s', names{k}); end
    cs = cases(sel(1));
    fprintf('=== smoke %s: target source %s, peak |tauT| %.2f Nm ===\n', ...
        cs.name, cs.target.source, max(abs(cs.target.tau)));
    [f, rep] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', struct('quiet', true));
    fprintf('smoke: f %.4f obj %.4f violEff %.2e feasible %d\n', f, rep.fObj, rep.violation, rep.feasible);
    fprintf('smoke: topViolator %s\n', rep.topViolator);
    fprintf('smoke: corridor depth %.3f max %.2f mm vs %s\n', rep.corridorDepthNorm, rep.corridorMaxMm, rep.corridorWhich);
    fn = fieldnames(rep.terms); s = 'smoke terms:'; for i = 1:numel(fn); s = [s sprintf(' %s=%.4f', fn{i}, rep.terms.(fn{i}))]; end; fprintf('%s\n', s);
    s = sprintf('smoke constraints %d:', numel(rep.cinfo)); for i = 1:numel(rep.cinfo); s = [s sprintf(' %s(%.2e,tol%.0e,v%d)', rep.cinfo(i).name, rep.cinfo(i).cNorm, rep.cinfo(i).tol, rep.cinfo(i).violated)]; end; fprintf('%s\n', s);
end
fprintf('SMOKE PASS\n');
