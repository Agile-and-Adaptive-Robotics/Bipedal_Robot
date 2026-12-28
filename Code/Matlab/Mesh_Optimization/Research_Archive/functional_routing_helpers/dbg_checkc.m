function dbg_checkc()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
oq = struct('quiet', true);
cCases = {'hip_flex_ext', 'hip_rot', 'hip_flex_extrot', 'knee_bowden', ...
    'foot_span', 'trunk_ercspn'};
for ic = 1:numel(cCases)
    cs = cases(strcmp({cases.name}, cCases{ic}));
    cs = cs(1);
    [fR, repR] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', oq);
    fprintf('%-16s rigid viol %.3e okC %d\n', cs.name, repR.violation, ...
        repR.violation < 1e-6 || repR.violation < 0.05);
end
% rigid-limit recovery on ic=1:2
for ic = 1:2
    cs = cases(strcmp({cases.name}, cCases{ic}));
    cs = cs(1);
    [~, repR] = fr_objective(C, cs, kin, cs.xSeed, 'rigid', oq);
    Cstiff = C;
    Cstiff.Xi.Xi0_flx = 0;
    Cstiff.Xi.Xi1 = C.Xi.Xi1 * 1e6;
    Cstiff.Xi.Xi2 = C.Xi.Xi2 * 1e6;
    Cstiff.Xi.wrapsOverride = 1e4;
    Cstiff.Xi.noCompliance = true;
    Cstiff.Xi.Xi3 = 0;
    [fS, repS] = fr_objective(Cstiff, cs, kin, cs.xSeed, 'compliant', oq);
    dTau = max(abs(repS.tauPrimary - repR.tauPrimary));
    fR2 = fr_objective(C, cs, kin, cs.xSeed, 'rigid', struct('quiet', true));
    dF = abs(fS - fR2);
    fprintf('rlr %-16s dTau %.3e dF %.3e ok %d\n', cs.name, dTau, dF, ...
        dTau < 0.05 && dF < 0.05);
end
diaOk = fr_diameterCheck(C);
fprintf('diaOk %d\n', diaOk);
wtOk = fr_wrappingCheck(C, kin, cases);
fprintf('wtOk %d\n', wtOk);
end
