function check_camVasInt()
%CHECK_CAMVASINT Task 3 verification: fr_camVasInt on the vas_int case.
% Serial MATLAB -batch; any failed check calls error().

C = fr_setup();
kin = fr_kinematics(C.osimStock);
T0 = tic;
fprintf('CAM: building fr_cases27 (27 contract cases, read-only)...\n');
CASES = fr_cases27(C, kin);
idx = find(strcmp({CASES.group}, 'vas_int'), 1);
assert(~isempty(idx), 'vas_int case missing from fr_cases27');
cs = CASES(idx);
fprintf(['CAM: vas_int case: map_id %d, dia %s, nBPA %d, rows %d, ' ...
    'cross [%d %d], L0Seed %.4f m\n'], cs.groupMapId, cs.diaStr, ...
    cs.seed.nBPA, cs.nRows, cs.cross(1), cs.cross(2), cs.L0Seed);

% ---- bounds mode -----------------------------------------------------------
[lb, ub] = fr_camVasInt('bounds', C, cs);
assert(numel(lb) == 14 && numel(ub) == 14, 'bounds vector size');
extent = ub - lb;
assert(all(extent > 0), 'bounds must have nonzero extent');
fprintf('CAM: bounds extent (min/max): %.4g / %.4g\n', min(extent), ...
    max(extent));

% ---- seed design + evaluation ----------------------------------------------
qL = cs.passes{1}.qStructs;
A0seed = cs.seedLoc(cs.movable(end).row, :);
xSeed = [0.02, -0.44, 0.016, 0, 0, 0, 0, pi / 2, 5, 0, 0, 5, ...
    cs.L0Seed, 2 * cs.fittingLength + 0.005]';
out = fr_camVasInt(C, cs, xSeed, kin, qL);
fprintf('CAM: %s\n', out.summary);
assert(numel(out.spanCam) == numel(qL), 'per-pose span count');
assert(all(isfinite(out.spanCam)), 'span must be finite');

% ---- per-pose table ---------------------------------------------------------
for i = 1:numel(qL)
    fprintf(['CAM: knee %6.1f deg: span %7.1f mm  arm %6.2f mm  wrap ' ...
        '%6.1f deg  pivotR %.3f per T\n'], ...
        rad2deg(qL{i}.knee_angle_r), 1e3 * out.spanCam(i), ...
        1e3 * out.momentArm(i), rad2deg(out.wrapAngle(i)), ...
        out.pivotReaction_N_perT(i));
end

% ---- closure status ---------------------------------------------------------
for k = 1:numel(out.c)
    fprintf('CAM: c(%d) %-28s = %+0.4e\n', k, out.clabels{k}, out.c(k));
end

% ---- per-variable finite-difference sensitivity (directive item 9) ---------
step = 0.02 * max(1e-3, ub - lb);
step(8) = 0.05;            % thB rad
step(10) = 0.05; step(11) = 0.05;   % u v
nMoved = 0;
for v = 1:14
    xp = xSeed;
    xp(v) = min(ub(v), xSeed(v) + step(v));
    if xp(v) == xSeed(v)
        xp(v) = max(lb(v), xSeed(v) - step(v));
    end
    o2 = fr_camVasInt(C, cs, xp, kin, qL);
    dSpan = max(abs(o2.spanCam - out.spanCam));
    dArm = max(abs(o2.momentArm - out.momentArm));
    dC = max(abs(o2.c - out.c));
    dGeo = max([max(abs(o2.pivotReaction_N_perT - ...
        out.pivotReaction_N_perT)), ...
        abs(o2.tendon - out.tendon), abs(o2.L0 - out.L0)]);
    moved = (dSpan > 1e-9) || (dArm > 1e-9) || (dC > 1e-12) || ...
        (dGeo > 1e-12);
    nMoved = nMoved + double(moved);
    fprintf(['CAM: var %2d dSpan %9.3f mm dArm %8.3f mm dC %10.3e ' ...
        'dGeo %10.3e moved %d\n'], v, dSpan * 1e3, dArm * 1e3, dC, ...
        dGeo, moved);
    assert(moved, 'variable %d perturbation changed nothing', v);
end
fprintf(['CAM: %d/14 design variables demonstrably move geometry or ' ...
    'outputs\n'], nMoved);

% ---- obstacle clearance check wired -----------------------------------------
fprintf(['CAM: min path clearance vs CAD obstacles: %.1f mm (clamp 30, ' ...
    'clearance-only use)\n'], out.minPathClearance_m * 1e3);

% ---- an infeasible cam is caught (min-radius violation) ---------------------
xBad = xSeed;
xBad(3) = 0.006;   % r0 below the 6 mm floor once harmonics included
oBad = fr_camVasInt(C, cs, xBad, kin, qL);
assert(any(oBad.c > 0), 'infeasible cam must produce c > 0');
fprintf('CAM: infeasible cam caught: c(cam_min_radius) = %+0.4e\n', ...
    oBad.c(1));

fprintf('CHECK_CAMVASINT PASS (%.1f s)\n', toc(T0));
end
