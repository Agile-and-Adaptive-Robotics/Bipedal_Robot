function dbg_kin()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
ex = jsondecode(fileread(fullfile(C.geom, 'extraction_robotbody.json')));
q = struct();
fn = fieldnames(ex.poses.neutral.realized_deg);
for i = 1:numel(fn)
    q.(fn{i}) = ex.poses.neutral.realized_deg.(fn{i}) / rad2deg(1);
    fprintf('q.%s = %.6f\n', fn{i}, q.(fn{i}));
end
btg = ex.bodyTransformsInGround.neutral;
bn = fieldnames(btg);
for ib = 1:numel(bn)
    T = fr_bodyT(kin, q, bn{ib});
    fprintf('%-8s mine p=[%.4f %.4f %.4f] gt p=[%.4f %.4f %.4f] dp=%.3f mm\n', ...
        bn{ib}, T(1:3,4), btg.(bn{ib}).p, ...
        norm(T(1:3,4) - btg.(bn{ib}).p) * 1000);
end
end
