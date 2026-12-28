function build_signed_targets_mat()
%BUILD_SIGNED_TARGETS_MAT Combine the 27 per-group signed-target JSONs
% (campaign_20261103/targets_v2/) into one struct-array .mat of record:
% one row per GROUP PER CELL (27 x 9 = 243 rows), plus a meta record.
%
% Writes ONLY the new file signed_targets.mat; no stage-1 file is touched
% and no struct-form load is bare-saved (everything is rebuilt from the
% group JSONs of record).

repo = 'D:/GitHub/Bipedal_Robot';
camp = fullfile(repo, 'Code', 'Matlab', 'Mesh_Optimization', ...
    'Functional_Routing_20261027', 'campaign_20261103');
tv = fullfile(camp, 'targets_v2');
files = dir(fullfile(tv, '*_signed_targets.json'));
assert(numel(files) == 27, 'expected 27 group JSONs, found %d', ...
    numel(files));

rows = struct([]);
order = zeros(1, numel(files));
recs = cell(1, numel(files));
for k = 1:numel(files)
    T = jsondecode(fileread(fullfile(files(k).folder, files(k).name)));
    recs{k} = T;
    order(k) = T.map_id;
end
[~, ord] = sort(order);
recs = recs(ord);

n = 0;
for g = 1:numel(recs)
    T = recs{g};
    nCells = numel(T.cells);
    for k = 1:nCells
        cellK = T.cells(k);
        n = n + 1;
        rows(n).group = T.group;
        rows(n).map_id = T.map_id;
        rows(n).primaryDof = T.primaryDof;
        rows(n).cellIdx = cellK.index;
        rows(n).requested_rad = cellK.requested_rad;
        rows(n).requested_deg = cellK.requested_deg;
        rows(n).realized_rad = cellK.realized_rad;
        rows(n).realized_deg = cellK.realized_deg;
        rows(n).clamped = cellK.clamped;
        rows(n).tau_target_Nm = cellK.tau_target_Nm;
        ms = cellK.muscles;
        rows(n).stockMuscles = T.stockMuscles;
        rows(n).muscleNames = {ms.muscle};
        rows(n).musclePathLength_m = [ms.pathLength_m];
        rows(n).muscleNceRigidTendon = [ms.nce_rigid_tendon];
        rows(n).muscleFlActive = [ms.fl_active];
        rows(n).muscleF_N = [ms.F_m_N];
        rows(n).muscleMomentArm_m = [ms.momentArm_m];
        rows(n).muscleTauContrib_Nm = [ms.tau_contrib_Nm];
    end
end
assert(n == 243, 'expected 243 rows, built %d', n);

meta = struct();
meta.gridSource = fullfile(repo, 'tmp', 'functional_routing_20261103', ...
    'grid_export.json');
meta.model = 'Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim';
meta.targetContract = fullfile(repo, 'Code', 'Matlab', ...
    'Mesh_Optimization', 'Functional_Routing_20261027', ...
    'targets_20261103', 'target_contract.json');
meta.groupOrder = cellfun(@(T) T.group, recs, 'UniformOutput', false);
meta.convention = recs{1}.convention;
meta.forceLengthTreatment = recs{1}.forceLengthTreatment;
meta.curveDomain = recs{1}.curveDomain;
meta.verification = ['verify_signed_targets.py: primary route (central ' ...
    'FD of Muscle::getLength, r = -dL/dq) max abs difference ' ...
    '6.645e-09 N.m over 5 sampled (group, cell) pairs - PASS (< 1e-6)'];

out = fullfile(tv, 'signed_targets.mat');
save('-v7', out, 'rows', 'meta');
fprintf('BUILD_MAT: wrote %s (%d rows)\n', out, n);
end
