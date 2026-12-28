function dbg_case()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
try
    cases = fr_cases(C, kin);
    fprintf('cases ok: %s\n', strjoin({cases.name}, ', '));
catch e
    fprintf('CASE ERR: %s\n', e.message);
    for st = 1:min(8, numel(e.stack))
        fprintf('  at %s:%d\n', e.stack(st).name, e.stack(st).line);
    end
end
end
