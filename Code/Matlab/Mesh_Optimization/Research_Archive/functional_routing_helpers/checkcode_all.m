function checkcode_all()
camp = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027';
files = [dir(fullfile(camp, 'campaign_20261103', '**', '*.m')); ...
    dir(fullfile(camp, 'sensitivity_gate.m'))];
nWarn = 0;
for i = 1:numel(files)
    f = fullfile(files(i).folder, files(i).name);
    r = checkcode(f, '-id');
    if ~isempty(r)
        fprintf('--- %s\n', strrep(f, camp, '...'));
        for k = 1:numel(r)
            fprintf('  L%d: %s\n', r(k).line, r(k).message);
            nWarn = nWarn + 1;
        end
    end
end
fprintf('TOTAL files %d, findings %d\n', numel(files), nWarn);
end
