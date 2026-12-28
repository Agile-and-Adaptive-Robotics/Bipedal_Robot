addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
sz = jsondecode(fileread(fullfile(C.camp, 'sizing_winners.json')));
if iscell(sz.groups); gl = sz.groups; else; gl = arrayfun(@(g) g, sz.groups, 'UniformOutput', false); end
overrides = containers.Map('KeyType','char','ValueType','any');
for i = 1:numel(gl)
    g = gl{i};
    overrides(g.name) = struct('diaStr', g.diaStr, 'nBPA', g.nBPA, 'family', g.family, 'gain', g.gain);
end
cases = fr_cases27(C, kin, overrides);
sel = find(strcmp({cases.name}, 'vas_int')); cs = cases(sel(1));
S = load(fullfile(C.camp, 'run_0', 'checkpoints', 'vas_int_rigid.mat'));
fprintf('warm design class %s nX %d vs case nX %d\n', class(S.design), S.nX, cs.nX);
opts = struct('quiet', true, 'budget', 20, 'envelopes', {{}}, 'x0Override', S.design);
try
    [x0, ~, info] = fr_solveCase(C, cs, kin, 'rigid', opts);
    fprintf('solve ok f %.3f\n', info.fBest);
catch err
    fprintf(2, 'ERROR %s\n%s\n', err.identifier, getReport(err, 'extended', 'hyperlinks', 'off'));
end
