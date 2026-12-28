files = { ...
 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_layeringProof.m', ...
 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/obj/fr_objective.m', ...
 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_weightSensitivity.m'};
total = 0;
for i = 1:numel(files)
    msgs = checkcode(files{i});
    fprintf('%s: %d finding(s)\n', files{i}, numel(msgs));
    for j = 1:numel(msgs)
        fprintf('  L%d: %s\n', msgs(j).line, msgs(j).message);
    end
    total = total + numel(msgs);
end
fprintf('TOTAL findings: %d\n', total);
