function scan_parse()
camp = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103';
files = [dir(fullfile(camp, '**', '*.m')); dir(fullfile(camp, 'fr_*.m'))];
seen = containers.Map();
for i = 1:numel(files)
    f = fullfile(files(i).folder, files(i).name);
    if isKey(seen, f)
        continue
    end
    seen(f) = true;
    r = checkcode(f, '-id');
    bad = r(contains({r.message}, 'missing a closing') | ...
        contains({r.message}, 'Parse error') | ...
        contains({r.message}, 'not terminated'));
    if ~isempty(bad)
        fprintf('%s\n', strrep(f, camp, '...'));
        for k = 1:numel(bad)
            fprintf('  L%d: %s\n', bad(k).line, bad(k).message);
        end
    end
end
disp('scan done');
end
