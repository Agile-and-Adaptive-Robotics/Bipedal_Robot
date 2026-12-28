function smoke1()
%SMOKE1 stage-1 machinery smoke: kinematics validation + case build +
% one rigid evaluation on the psoas demonstrator.
try
    addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
    C = fr_setup();
    fprintf('setup ok\n');
    kin = fr_kinematics(C.osimStock);
    kv = fr_validateKin(C, kin);
    fprintf('kinematics maxErr %.6f mm, maxRot %.6f deg\n', kv.maxErrMm, kv.maxRotErrDeg);
    for pn = fieldnames(kv.perPose)
        fprintf('  %s: %.4f mm / %.4f deg\n', pn{1}, ...
            kv.perPose.(pn{1}).maxErrMm, kv.perPose.(pn{1}).maxRotErrDeg);
    end
    cases = fr_cases(C, kin);
    fprintf('cases: %s\n', strjoin({cases.name}, ', '));
    for i = 1:numel(cases)
        cs = cases(i);
        fprintf('  %-16s rows %d cross %s | %d mov | L0seed %.4f m | tendonSeed %.4f | spanReq %.4f | peakTarget %.1f N (contract %.0f) \n', ...
            cs.name, cs.nRows, mat2str(cs.crossFor{1}), numel(cs.movable), ...
            cs.L0Seed, cs.tendonSeed, cs.seedSpan.requiredSpan_m, ...
            cs.target.peakAbs, cs.target.contractMifN);
    end
    cs = cases(strcmp({cases.name}, 'hip_flex_ext'));
    cs = cs(1);
    [f, rep] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', struct('quiet', true));
    fprintf('\nEVAL hip_flex_ext rigid: f=%.5f obj=%.5f viol=%.3e cmax=%.3e\n', ...
        f, rep.fObj, rep.violation, max([rep.c(:); 0]));
    fprintf('tau primary: '); fprintf('%.2f ', rep.tauPrimary); fprintf('\n');
    fprintf('tau target : '); fprintf('%.2f ', rep.tauTarget); fprintf('\n');
    fprintf('tau class  : '); fprintf('%.2f ', rep.tauClassCrossCheck); fprintf('\n');
    fprintf('c labels: %s\n', strjoin(rep.clabels, ', '));
    fprintf('c values: '); fprintf('%.3g ', rep.c); fprintf('\n');
catch e
    fprintf('SMOKE ERROR: %s | %s\n', e.identifier, e.message);
    for st = 1:min(6, numel(e.stack))
        fprintf('  at %s:%d\n', e.stack(st).name, e.stack(st).line);
    end
end
end
