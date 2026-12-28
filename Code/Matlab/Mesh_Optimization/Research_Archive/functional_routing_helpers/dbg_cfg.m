addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
setenv('FR_TARGETS_SKIP', '1'); cln = onCleanup(@() setenv('FR_TARGETS_SKIP', ''));
kin = fr_kinematics(C.osimStock);
om = containers.Map('KeyType','char','ValueType','any');
om('ercspn') = struct('diaStr','20','nBPA',3,'family','L','gain',2);
try
    csK = fr_cases27(C, kin, om);
    fprintf('case built OK: dia %s nBPA %d\n', csK(1).diaStr, csK(1).seed.nBPA);
    so = struct('quiet', true, 'budget', 5, 'envelopes', {{}});
    [x0, rep, info] = fr_solveCase(C, csK(1), kin, 'rigid', so);
    fprintf('solve OK f %.3f\n', info.fBest);
catch err
    fprintf(2, 'ERROR %s\n%s\n', err.identifier, getReport(err, 'extended', 'hyperlinks', 'off'));
end
