function verify_xi_picks_20261103()
% Verify Xi pick rows cited by the functional-routing target contract:
%   flexor  : minimizeFlxPin10_results.mat row 77 (Xi0,Xi1,Xi2)
%   extensor: minimizeExt10mmX3_results.mat row 32 (Xi0,Xi1,Xi2,Xi3)
% Loads only; never saves.
base = 'D:/GitHub/Bipedal_Robot/Testing_Data/2022_02_Festo/';

flex = load(fullfile(base, 'minimizeFlxPin10_results.mat'), 'filtered_results', 'xCols');
fprintf('FLX xCols (column indices): %s\n', join_labels(flex.xCols));
g = flex.filtered_results(77, flex.xCols(:)');
fprintf('FLX row77 Xi0=%.6g m  Xi1=%.6g N/m  Xi2=%.6g N/m\n', g(1), g(2), g(3));

ext = load(fullfile(base, 'minimizeExt10mmX3_results.mat'), 'filtered_results', 'xCols');
fprintf('EXT xCols (column indices): %s\n', join_labels(ext.xCols));
g2 = ext.filtered_results(32, ext.xCols(:)');
fprintf('EXT row32 Xi0=%.6g m  Xi1=%.6g N/m  Xi2=%.6g N/m  Xi3=%.6g\n', ...
    g2(1), g2(2), g2(3), g2(4));

fprintf('LOCK-CHECK flexor Xi1/Xi2 vs extensor Xi1/Xi2 equal: %d\n', ...
    abs(g(2)-g2(2)) < 1e-9 && abs(g(3)-g2(3)) < 1e-9);
end

function s = join_labels(c)
% xCols may be a char row vector, char matrix, or cellstr.
if ischar(c)
    if size(c,1) > 1
        c = cellstr(c);
    else
        c = {strtrim(c)};
    end
end
s = strjoin(string(c), ' | ');
end
