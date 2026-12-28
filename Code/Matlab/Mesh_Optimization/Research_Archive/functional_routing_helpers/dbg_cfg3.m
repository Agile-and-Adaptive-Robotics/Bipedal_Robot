addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
fprintf('build 1: full base set...\n');
CASES = fr_cases27(C, kin);
fprintf('  ok (%d cases)\n', numel(CASES));
om = containers.Map('KeyType','char','ValueType','any');
om('ercspn') = struct('diaStr','20','nBPA',3,'family','L','gain',2);
fprintf('build 2: ercspn with override...\n');
try
    csK = fr_cases27(C, kin, om);
    fprintf('  ok\n');
catch err
    fprintf(2, 'BUILD2 ERROR %s\n%s\n', err.identifier, getReport(err, 'extended', 'hyperlinks', 'off'));
end
