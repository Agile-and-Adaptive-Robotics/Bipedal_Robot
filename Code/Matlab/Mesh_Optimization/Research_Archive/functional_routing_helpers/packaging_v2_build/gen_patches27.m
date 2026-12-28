function gen_patches27()
%GEN_PATCHES27 Task 2: attachment surface patches of record, per group.
%
% Instantiates fr_cases27 (the contract-driven case builder of record),
% extracts every movable attachment's bounded anatomical surface patch
% (fr_patch conventions: patch ball radius in mm around the seed on the
% owning bone cloud, (u,v) in [-1,1]^2, mount standoff s in mm bounded by
% fr_setup C.standoff_mm) and writes
% campaign_20261103/packaging_v2/attachment_patches.json.
%
% Also runtime-demonstrates the z=0 centerline rule inputs: for every case
% seed anchor at every pass-1 pose, the pelvis-frame z is computed exactly
% the way fr_objective's fr_rowZPelvis computes it (fr_chainT into the
% pelvis frame) and the minimum is printed. The ENFORCEMENT of record is
% in fr_objective.m (see the citation printed at the end).

C = fr_setup();
kin = fr_kinematics(C.osimStock);
CASES = fr_cases27(C, kin);
nC = numel(CASES);

entries = cell(1, 0);
zminGlobal = inf;
violators = cell(1, 0);
for i = 1:nC
    cs = CASES(i);
    for m = 1:numel(cs.movable)
        mv = cs.movable(m);
        r = mv.row;
        if r == 1
            role = 'origin';
        elseif r == cs.nRows
            role = 'insertion';
        else
            role = 'via';
        end
        e = struct();
        e.group = cs.group;
        e.map_id = cs.groupMapId;
        e.case = cs.name;
        e.row = r;
        e.role = role;
        e.owning_body = cs.rowOwning{r};
        e.cloud = mv.cloud;
        e.seed_owning_body_frame_m = cs.seedLoc(r, :);
        e.patch_radius_mm = mv.radius_mm;
        e.patch_center_m = mv.patch.seed;
        e.patch_frame = struct('e1', mv.patch.e1, 'e2', mv.patch.e2, ...
            'n_outward', mv.patch.n);
        e.standoff_mm = C.standoff_mm;
        e.parameterization = ['(u,v) in [-1,1]^2 tangential in (e1,e2); ' ...
            'project = nearest cloud point to seed + Rpatch*(u*e1+v*e2) ' ...
            '+ (s/1000)*n (fr_patch.m:69-84)'];
        e.provenance = ['fr_cases27 builder (stock gait2392_simbody ' ...
            'route seeds per target_contract.json winners; patch defined ' ...
            'by fr_patch on the Bone_Mesh_Plots cloud of record)'];
        entries{end + 1} = e; %#ok<AGROW>
    end
    % z=0 rule demonstration over pass-1 poses (fr_objective's exact z
    % computation: fr_chainT(kin, q, rowFrame, 'pelvis'))
    for p = 1:numel(cs.passes)
        qL = cs.passes{p}.qStructs;
        mask = cs.rowUse{p};
        absRows = find(mask);
        for k = 1:numel(qL)
            q = qL{k};
            for u = 1:numel(absRows)
                rAbs = absRows(u);
                frame = cs.rowFrame{p}{rAbs};
                % exactly fr_objective's loc chain: rowExpr FIRST (the
                % re-expression matrix), then the pelvis chain transform
                pl = cs.seedLoc(rAbs, :);
                ex = cs.rowExpr{p}{rAbs};
                if ~isempty(ex)
                    pl = (ex(1:3, 1:3) * pl(:) + ex(1:3, 4))';
                end
                T = fr_chainT(kin, q, frame, 'pelvis');
                z = (T(1:3, 1:3) * pl' + T(1:3, 4));
                zminGlobal = min(zminGlobal, z(3));
                if z(3) < 0
                    violators{end + 1} = sprintf( ...
                        '%s row %d (%s) z=%.1f mm at %s=%.2f deg', ...
                        cs.group, rAbs, frame, z(3) * 1e3, ...
                        cs.passes{p}.sweptCoord, ...
                        rad2deg(cs.passes{p}.th1(k)));  %#ok<AGROW>
                end
            end
        end
    end
end

out = struct();
out.spec = 'functional_routing_attachment_patches_v2';
out.created = '2026-11-04';
out.rule = ['HARD z=0 centerline rule (handoff item 8): sideSign*z_pelvis ' ...
    '>= 0 for every candidate attachment and mount anchor at EVERY ' ...
    'evaluated pose. sideSign = +1 (right side of record). Enforced as ' ...
    'hard constraint centerline_z0 in fr_objective.m:131-143 ' ...
    '(zmin over all rows/poses, cvec = -zmin) via fr_rowZPelvis ' ...
    'fr_objective.m:411-417 (fr_chainT into the pelvis frame); ' ...
    'sideSign definition in objective_spec.json hard_constraints[0]. ' ...
    'The rule is per-attachment-side; seeds may not switch sides (no ' ...
    'sign flips or absolute values).'];
out.patch_conventions = ['bounded surface patch on the owning bone cloud ' ...
    '(Bone_Mesh_Plots, body frame) with mount standoff in mm; ' ...
    'fr_setup.standoff_mm = [1 12]; anatomically tight per the ' ...
    'registration RULE in packaging_v2/registration_report.json'];
out.n_entries = numel(entries);
out.seed_zmin_pelvis_m = zminGlobal;
out.entries = entries;
W = jsonencode(out, 'PrettyPrint', true);
fid = fopen(fullfile(C.camp, 'packaging_v2', 'attachment_patches.json'), ...
    'w');
fwrite(fid, W);
fclose(fid);
fprintf(['GEN_PATCHES27: %d entries over %d cases written to ' ...
    'packaging_v2/attachment_patches.json\n'], numel(entries), nC);
fprintf(['GEN_PATCHES27: seed zmin in pelvis frame over ALL pass poses ' ...
    '= %.4f m. Enforcement of record = fr_objective centerline_z0 ' ...
    '(HARD). Seed crossings at sweep extremes are inputs the constraint ' ...
    'bites on (they are not results):\n'], zminGlobal);
for v = 1:numel(violators)
    fprintf('GEN_PATCHES27:   seed crossing: %s\n', violators{v});
end
if isempty(violators)
    fprintf('GEN_PATCHES27:   no seed crossings at any evaluated pose\n');
end
fprintf(['GEN_PATCHES27 z=0 enforcement citations: fr_objective.m:131-143 ' ...
    '(constraint build), fr_objective.m:411-417 (fr_rowZPelvis pelvis ' ...
    'frame via fr_chainT), objective_spec.json hard_constraints[0] ' ...
    '(sideSign = +1 definition), fr_solveCase/fr_groupSolve call ' ...
    'fr_objective every evaluation (spec re-read per solve).\n']);
end
