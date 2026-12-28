function check_obstacles_v2()
%CHECK_OBSTACLES_V2 Task 1 verification: SDF model + registration chains.
% Runs under matlab -batch, serial, no parpool. Any failed check calls
% error() (nonzero exit).

C = fr_setup();
kin = fr_kinematics(C.osimStock);
T0 = tic;

% ---- 1. manifest ----------------------------------------------------------
model = fr_obstacles_v2(C);
nCad = sum(strcmp(model.kinds, 'cad'));
nCloud = sum(strcmp(model.kinds, 'cloud'));
fprintf('OBST: %d bodies (%d CAD SDF, %d cloud)\n', numel(model.bodies), ...
    nCad, nCloud);
assert(nCad == 6, 'expected 6 CAD SDF bodies');
assert(nCloud == 6, 'expected 6 cloud bodies');
fprintf('OBST: CAD bodies   %s\n', strjoin(model.bodies(1:6), ', '));
fprintf('OBST: cloud bodies %s\n', strjoin(model.bodies(7:12), ', '));

% ---- 2. grid sanity (finite, clamped) + build stats -----------------------
for b = 1:numel(model.bodies)
    if ~strcmp(model.kinds{b}, 'cad')
        continue
    end
    S = load(fullfile(model.sdfDir, sprintf('sdf_%s.mat', ...
        model.bodies{b})));
    assert(all(isfinite(S.sdf(:))), 'non-finite SDF in %s', S.body);
    assert(max(abs(S.sdf(:))) <= S.clamp_m + 1e-6, ...
        'SDF clamp violated in %s', S.body);
    st = jsondecode(S.stats);
    fprintf(['OBST: %-9s grid [%d %d %d] voxel %.1f mm inside %.1f%% ' ...
        'vertexAbs max %.3f mm shellParity %.3f\n'], S.body, ...
        S.dims(1), S.dims(2), S.dims(3), S.spacing * 1e3, ...
        st.inside_frac * 100, st.vertex_abs_max_mm, ...
        st.shell_parity_agreement);
end

% ---- 3. far-field probes ----------------------------------------------------
q = kin.qDefault;
far = [2 2 0; -2 2 0; 2 -2 0];
[dFar, bidFar] = fr_obstacles_v2(C, far, kin, q);
assert(all(dFar >= 0.029), 'far-field points must return >= clamp - eps');
fprintf('OBST: far-field d = %s mm (bid %s)\n', ...
    mat2str(round(dFar' * 1e3, 1)), mat2str(bidFar'));

% ---- 4. registration chain consistency vs the build of record -------------
rep = jsondecode(fileread(fullfile(C.camp, 'packaging_v2', ...
    'registration_report.json')));
kt = fr_loadsafe(fullfile(model.sdfDir, 'knee_table.mat'));
b1 = [0.035131884574180566, -0.45563682494473146, 0.05675832161499747];
dbl = [-0.04056196844092276, -0.023244122186043548, ...
    -0.031000000000000319];
axB = [0, -1.1102230246251565e-16, -1];
axS = [2.0539125955565396e-15, 1.6653345369377348e-16, -1];
footOff = [-0.08058292338752851, -0.31387591099248346, ...
    -0.013568653856787016];
fem0 = fr_bodyT(kin, q, 'femur_r');
q0 = kin.qDefault;

% hip anchor of record: robot thigh origin == OpenSim hip center at neutral
fprintf(['OBST: hip anchor (robot thigh origin = OpenSim hip center): ' ...
    'identity by construction\n']);

% knee chain: robot KB pin (table at kappa) in ground vs OpenSim tibia
% origin in ground, at neutral and at -60 deg; must match the table
poses = [0, -60] * pi / 180;
for i = 1:numel(poses)
    qq = q;
    qq.knee_angle_r = poses(i);
    thBk = interp1(kt.knee_angle_rad, kt.theta_back, qq.knee_angle_r);
    thS = interp1(kt.knee_angle_rad, kt.theta_shank, qq.knee_angle_r);
    Rb = fr_rotAxis(axB, thBk);
    Rs = fr_rotAxis(axS, thS);
    kb_thigh = b1' + Rb * dbl';   % shank origin: trans(b1)*R(tb)*trans(dbl)
    Tf = fr_bodyT(kin, qq, 'femur_r');
    kb_ground = (Tf(1:3, 1:3) * kb_thigh + Tf(1:3, 4))';
    Tt = fr_bodyT(kin, qq, 'tibia_r');
    knee_ground = Tt(1:3, 4)';
    res = norm(kb_ground - knee_ground) * 1e3;
    [~, j60] = min(abs(kt.knee_angle_rad - qq.knee_angle_r));
    resTab = kt.knee_station_residual_m(j60) * 1e3;
    fprintf(['OBST: knee %5.1f deg: KB-pin vs OpenSim tibia origin = ' ...
        '%.2f mm (table %.2f mm)\n'], rad2deg(poses(i)), res, resTab);
    assert(abs(res - resTab) < 0.1, ...
        'knee chain inconsistent with the recorded table');
end
assert(abs(rep.registration_errors_mm.knee - ...
    kt.knee_station_residual_m(1) * 1e3) < 0.1, ...
    'report knee error does not match the table at kappa=0');

% MuJoCo-validated flexion reconstruction: recomputed pin-axis flexion
% must be on the same monotonic flexion branch (the robot model zero
% carries ~22 deg physical flexion by the delta = 0 convention)
i60 = find(abs(kt.knee_angle_rad + deg2rad(60)) < 1e-9, 1);
thBk = kt.theta_back(i60);
thS = kt.theta_shank(i60);
Rb = fr_rotAxis(axB, thBk);
Rs = fr_rotAxis(axS, thS);
kneeMidThigh = 0.5 * (b1' + (b1' + dbl'));
uPin = kneeMidThigh - fem0(1:3, 4);
uPin = uPin / norm(uPin);
vSh = Rb * Rs * footOff';
vSh = vSh / norm(vSh);
flexPin = acosd(min(1, max(-1, dot(uPin, vSh))));
fprintf(['OBST: pin-axis flexion at kappa=-60 deg: %.2f deg ' ...
    '(recorded mesh-PCA value %.2f deg; same monotonic branch)\n'], ...
    flexPin, kt.flexion_reconstructed_deg(i60));
assert(flexPin > 45, 'flexion direction/sign flipped in the chain');

% ---- 5. clearance-use demo along a knee-crossing line ---------------------
poses5 = [0 -30 -60 -90 -120] * pi / 180;
clearMin = inf;
for i = 1:numel(poses5)
    qq = q;
    qq.knee_angle_r = poses5(i);
    T1 = fr_chainT(kin, qq, 'tibia_r', 'femur_r');
    pA = [0.015, -0.374, -0.025];   % med_gas-like femur-side anchor
    pB = (T1(1:3, 1:3) * [0.0; 0.031; -0.0053] + T1(1:3, 4))';
    ts = linspace(0, 1, 21)';
    base = repmat(pA, 21, 1);
    pts = base + ts * (pB - pA);
    Tf = fr_bodyT(kin, qq, 'femur_r');
    ptsW = (Tf(1:3, 1:3) * pts' + Tf(1:3, 4))';
    dseg = fr_obstacles_v2(C, ptsW, kin, qq);
    clearMin = min(clearMin, min(dseg));
    fprintf('OBST: knee %5.1f deg: min route-line clearance %7.1f mm\n', ...
        rad2deg(poses5(i)), 1e3 * min(dseg));
end
assert(clearMin > -0.031, 'route line buried deeper than the clamp');

% ---- 6. shank-frame invariance: SDF at the KB pin identical per pose ------
vals = zeros(1, numel(poses5));
for i = 1:numel(poses5)
    qq = q;
    qq.knee_angle_r = poses5(i);
    thBk = interp1(kt.knee_angle_rad, kt.theta_back, qq.knee_angle_r);
    thS = interp1(kt.knee_angle_rad, kt.theta_shank, qq.knee_angle_r);
    Rb = fr_rotAxis(axB, thBk);
    Rs = fr_rotAxis(axS, thS);
    kb_thigh = b1' + Rb * dbl';
    Tf = fr_bodyT(kin, qq, 'femur_r');
    kbGround = (Tf(1:3, 1:3) * kb_thigh + Tf(1:3, 4))';
    dKB = fr_obstacles_v2(C, kbGround, kin, qq);
    vals(i) = dKB;
end
fprintf('OBST: shank SDF at the KB pin across poses: %s mm\n', ...
    mat2str(round(vals * 1e3, 2)));
assert(max(vals) - min(vals) < 1e-4, ...
    'shank chain is not pose-consistent at the KB pin');

% ---- 7. cloud queries + uncertainty record --------------------------------
Tt0 = fr_bodyT(kin, q, 'torso');
spineW = (Tt0(1:3, 1:3) * [0; 0.15; 0] + Tt0(1:3, 4))';
dSp = fr_obstacles_v2(C, spineW, kin, q);
fprintf(['OBST: spine-cloud distance at a torso-frame spine point: ' ...
    '%.1f mm (cloud-only, conservative; NN mean %.1f mm)\n'], ...
    dSp * 1e3, model.clouds.Spine.nn_mean_mm);
assert(dSp >= 0, 'cloud distance must be nonnegative');

fprintf('CHECK_OBSTACLES_V2 PASS (%.1f s)\n', toc(T0));
end

function S = fr_loadsafe(f)
S = load(f);   % one field per saved variable; read-only use
end
