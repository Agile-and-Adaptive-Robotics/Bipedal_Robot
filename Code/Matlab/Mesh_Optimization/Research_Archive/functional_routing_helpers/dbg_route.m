function dbg_route()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103'); addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/routes', 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/kin');
try
    r = fr_muscleroute('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim', 'psoas_r');
    for i = 1:numel(r.points)
        P = r.points{i};
        fprintf('%s %s %s loc=[%s]\n', P.name, P.type, P.body, mat2str(P.loc, 4));
    end
catch e
    fprintf('ERR: %s\n', e.message);
    for st = 1:numel(e.stack)
        fprintf('  at %s:%d\n', e.stack(st).name, e.stack(st).line);
    end
end
end
