addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases27(C, kin);
cs = cases(strcmp({cases.name}, 'vas_int')); cs = cs(1);
[~, rep] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', struct('quiet', true));
fn = fieldnames(rep.terms);
for i = 1:numel(fn)
    fprintf('  term %-28s = %g\n', fn{i}, rep.terms.(fn{i}));
end
cv = rep.c;
cl = rep.clabels;
for i = 1:numel(cv)
    if ~isfinite(cv(i))
        fprintf('  NONFINITE CONSTRAINT %s = %g\n', cl{i}, cv(i));
    end
end
fprintf('tauPrim finite: %d / %d ; anyNaN: %d\n', sum(isfinite(rep.tauPrimary)), numel(rep.tauPrimary), any(isnan(rep.tauPrimary)));
fprintf('tauTarget finite: %d ; anyNaN: %d\n', sum(isfinite(rep.tauTarget)), any(isnan(rep.tauTarget)));
