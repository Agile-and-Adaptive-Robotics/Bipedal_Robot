function test_loader()
%TEST_LOADER Validate fr_loadSignedTargets against the real fr_cases27 grid.
% 1) All 27 groups load and validate against their fr_cases27 case struct.
% 2) Spot-check tau values against the builder's stdout of record.
% 3) Negative tests: perturbed grid and wrong dof must ERROR loudly.

repo = 'D:/GitHub/Bipedal_Robot';
camp = fullfile(repo, 'Code', 'Matlab', 'Mesh_Optimization', ...
    'Functional_Routing_20261027', 'campaign_20261103');
addpath(camp);
C = fr_setup();
kin = fr_kinematics(C.osimStock);
CASES = fr_cases27(C, kin);
nG = numel(CASES);

nOk = 0;
for i = 1:nG
    cs = CASES(i);
    [tau, T] = fr_loadSignedTargets(cs.name, cs);
    assert(numel(tau) == numel(cs.passes{1}.th1), ...
        'count mismatch for %s', cs.name);
    assert(strcmp(T.primaryDof, cs.passes{1}.sweptCoord));
    nOk = nOk + 1;
end
fprintf('LOADER: %d/%d groups loaded + validated against fr_cases27\n', ...
    nOk, nG);

% spot values (builder log of record)
[~, Tv] = fr_loadSignedTargets('vas_int', CASES(11));
fprintf('LOADER: vas_int cell 6 tau = %.9f (expect 180.819068270)\n', ...
    Tv.cells(6).tau_target_Nm);
[~, Ts] = fr_loadSignedTargets('semimem', CASES(5));
fprintf('LOADER: semimem cell 9 tau = %.9f (expect -46.532900219)\n', ...
    Ts.cells(9).tau_target_Nm);
assert(abs(Tv.cells(6).tau_target_Nm - 180.819068270) < 1e-6);
assert(abs(Ts.cells(9).tau_target_Nm - (-46.532900219)) < 1e-6);

% vector-form grid input
tauVec = fr_loadSignedTargets('semimem', CASES(5).passes{1}.th1);
assert(numel(tauVec) == 9);

% negative test 1: perturbed grid must error
bad = CASES(11).passes{1}.th1;
bad(6) = bad(6) + 1e-6;
caught = false;
try
    fr_loadSignedTargets('vas_int', bad);
catch err
    caught = strcmp(err.identifier, 'fr_loadSignedTargets:GridMismatch');
    fprintf('LOADER: perturbed-grid error caught as expected (%s)\n', ...
        err.identifier);
end
assert(caught, 'perturbed grid did NOT error');

% negative test 2: wrong group name must error
caught2 = false;
try
    fr_loadSignedTargets('no_such_group', CASES(1).passes{1}.th1);
catch err
    caught2 = strcmp(err.identifier, 'fr_loadSignedTargets:Missing');
    fprintf('LOADER: missing-group error caught as expected (%s)\n', ...
        err.identifier);
end
assert(caught2, 'missing group did NOT error');

% negative test 3: wrong dof must error
caught3 = false;
try
    fr_loadSignedTargets('vas_int', CASES(1));  % trunk case, lumbar sweep
catch err
    caught3 = strcmp(err.identifier, 'fr_loadSignedTargets:Dof');
    fprintf('LOADER: wrong-dof error caught as expected (%s)\n', ...
        err.identifier);
end
assert(caught3, 'wrong dof did NOT error');

fprintf('LOADER_TEST_OK\n');
end
