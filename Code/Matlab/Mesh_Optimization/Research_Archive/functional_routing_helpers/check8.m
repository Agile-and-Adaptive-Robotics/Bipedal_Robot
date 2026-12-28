f = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_weightSensitivity.m';
msgs = checkcode(f);
fprintf('fr_weightSensitivity: %d finding(s)\n', numel(msgs));
for j = 1:numel(msgs); fprintf('  L%d: %s\n', msgs(j).line, msgs(j).message); end
