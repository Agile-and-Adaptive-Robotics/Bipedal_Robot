addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases27(C, kin);
fprintf('%-10s %-6s %-6s %-6s\n', 'group', 'tgt+', 'seed+', 'agree');
agreeTot = 0; cellTot = 0;
for c = 1:numel(cases)
    cs = cases(c);
    [~, rep] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', struct('quiet', true));
    t = rep.tauTarget(:); r = rep.tauPrimary(:);
    n = min(numel(t), numel(r));
    agree = sum(sign(t(1:n)) == sign(r(1:n)) & abs(t(1:n)) > 1e-9);
    tot = sum(abs(t(1:n)) > 1e-9);
    fprintf('%-10s %5.0f %5.0f %5.0f\n', cs.name, sum(t(1:n) > 0), sum(r(1:n) > 0), agree);
    agreeTot = agreeTot + agree; cellTot = cellTot + tot;
end
fprintf('SEED SIGN CONCORDANCE: %d/%d cells (%.1f%%)\n', agreeTot, cellTot, 100*agreeTot/max(cellTot,1));
