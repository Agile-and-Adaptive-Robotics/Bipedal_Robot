function dbg_xml2()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/kin');
try
    kin = fr_kinematics('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim');
    fprintf('parsed joints: %s\n', strjoin(fieldnames(kin.joints), ','));
    fprintf('parsed offsets: %d\n', numel(fieldnames(kin.offsetFrames)));
catch e
    fprintf('PARSE ERR: %s\n', e.message);
    for st = 1:numel(e.stack)
        fprintf('  at %s:%d\n', e.stack(st).name, e.stack(st).line);
    end
end
end
