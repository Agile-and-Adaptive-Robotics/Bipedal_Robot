function dbg_spec()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
spec = jsondecode(fileread(fullfile(C.camp, 'objective_spec.json')));
fprintf('spec class %s, terms class %s numel %d\n', class(spec), class(spec.terms), numel(spec.terms));
if iscell(spec.terms)
    t1 = spec.terms{1};
    fprintf('term1 %s %s %.2g\n', t1.name, class(t1), t1.weight);
end
end
