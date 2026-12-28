addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
% replicate the search exactly: full base build, then per-config rebuild
CASES = fr_cases27(C, kin);
fprintf('base build ok (%d)\n', numel(CASES));
cfgs = struct('diaStr', {'20','20'}, 'nBPA', {2,3}, 'family', {'L','M'}, 'gain', {2,2});
for k = 1:2
    om = containers.Map('KeyType','char','ValueType','any');
    om('ercspn') = cfgs(k);
    try
        csK = fr_cases27(C, kin, om);
        fprintf('cfg %d built: movable class=%s size=[%d %d] isobject=%d\n', ...
            k, class(csK(1).movable), size(csK(1).movable,1), size(csK(1).movable,2), isobject(csK(1).movable));
        so = struct('quiet', true, 'budget', 5, 'envelopes', {{}});
        [~, ~, info] = fr_solveCase(C, csK(1), kin, 'rigid', so);
        fprintf('cfg %d solved f %.3f\n', k, info.fBest);
    catch err
        fprintf(2, 'cfg %d ERROR: %s\n', k, err.message);
        if exist('csK', 'var')
            fprintf('  movable: class=%s size=%s\n', class(csK(1).movable), mat2str(size(csK(1).movable)));
        end
    end
end
