f = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/obj/fr_objective.m';
msgs = checkcode(f);
fprintf('fr_objective: %d finding(s)\n', numel(msgs));
for j = 1:numel(msgs); fprintf('  L%d: %s\n', msgs(j).line, msgs(j).message); end
raw = fileread(f);
fprintf('non-ascii chars: %d\n', sum(double(raw) > 127));
