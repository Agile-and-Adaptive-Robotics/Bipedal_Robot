function ml_env_check
% Environment check for the reflex-demo repair: MATLAB, Simulink, the SNS library, the saved knee model.
root = 'D:/GitHub/Bipedal_Robot/Code/Matlab/SNS_Simscape';
disp(version); disp(computer);
try
    load_system('simulink'); disp('simulink loaded');
catch e
    disp(['simulink: ' e.message]);
end
addpath(root, fullfile(root, 'demos'), fullfile(root, 'gui'));
load_system('SNS_Library');
b = find_system('SNS_Library', 'SearchDepth', 1, 'Type', 'Block');
for i = 2:numel(b)
    fprintf('LIB %s | %s\n', b{i}, get_param(b{i}, 'BlockType'));
end
load_system(fullfile(root, 'demos', 'KneeReflexHuman.slx'));
top = find_system('KneeReflexHuman', 'SearchDepth', 1, 'Type', 'Block');
fprintf('KneeReflexHuman top-level blocks: %d\n', numel(top));
syn = find_system('KneeReflexHuman', 'SearchDepth', 1, 'Regexp', 'on', 'Name', '^syn_');
for i = 1:numel(syn)
    s = get_param(syn{i}, 'ObjectParameters');
    fprintf('SYN %s | gmax=%s Esyn=%s ThrPre=%s SlopePre=%s\n', syn{i}, get_param(syn{i}, 'gmax'), ...
        get_param(syn{i}, 'Esyn'), get_param(syn{i}, 'ThrPre'), get_param(syn{i}, 'SlopePre'));
end
for n = {'MN_ext', 'SN_Ia_ext', 'SN_Ib_ext'}
    b0 = ['KneeReflexHuman/' n{1}];
    fprintf('NEU %s | Vrest=%s Gm=%s Cm=%s Thr=%s Slope=%s\n', n{1}, get_param(b0, 'Vrest'), ...
        get_param(b0, 'Gm'), get_param(b0, 'Cm'), get_param(b0, 'Thr'), get_param(b0, 'Slope'));
end
disp('ENV_CHECK_DONE');
end
