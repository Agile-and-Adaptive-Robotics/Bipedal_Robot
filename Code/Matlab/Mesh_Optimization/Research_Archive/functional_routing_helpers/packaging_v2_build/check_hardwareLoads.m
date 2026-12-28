function check_hardwareLoads()
%CHECK_HARDWARELOADS Task 5 verification: fr_hardwareLoads.
% Serial MATLAB -batch; any failed check calls error().

C = fr_setup();
T0 = tic;

% ---- point checks ----------------------------------------------------------
% the handoff's documented overload case: 3x20 mm at G=2 -> ~1971 N cable,
% 3942 N reversing sheave vs the L family 3003 N: MUST flag
r1 = fr_hardwareLoads(1971, pi, 'L');
fprintf('HWL: T=%.0f N beta=180deg R=%.0f N vs L %.0f N -> ok=%d\n', ...
    r1.tension_N, r1.reaction_N, r1.capacity_N, r1.ok);
assert(~r1.ok && ~isempty(r1.flagged), ...
    'the documented trunk overload case must FLAG');
for i = 1:numel(r1.flagged)
    fprintf('HWL:   %s\n', r1.flagged{i});
end
% M family, moderate wrap: T=400, beta=90 -> R=565.7 <= 667 -> ok
r2 = fr_hardwareLoads(400, pi / 2, 'M');
fprintf('HWL: T=400 N beta=90deg R=%.1f N vs M %.0f N -> ok=%d\n', ...
    r2.reaction_N, r2.capacity_N, r2.ok);
assert(r2.ok);
% S family overload: T=250, beta=180 -> R=500 > 400 -> flag
r3 = fr_hardwareLoads(250, pi, 'S');
assert(~r3.ok);
fprintf('HWL: S overload caught: R=%.0f N > %.0f N\n', r3.reaction_N, ...
    r3.capacity_N);
% caveat must be attached to every result
assert(~isempty(r1.caveat) && contains(r1.caveat, 'UNRESOLVED'), ...
    'UNRESOLVED-convention caveat missing');
assert(r1.approved == false, 'no hardware approval may be claimed');
fprintf('HWL: caveat attached: %s\n', r1.caveat);
fprintf('HWL: approval status: %d (%s)\n', r1.approved, r1.approvalNote);

% ---- packaging inputs (handoff tables) -------------------------------------
pk = r1.packaging;
fprintf('HWL: two-sheave stacks: S %.3f / M %.3f / L %.3f mm\n', ...
    pk.stackTwoSheave_mm.S, pk.stackTwoSheave_mm.M, ...
    pk.stackTwoSheave_mm.L);
fprintf('HWL: Bowden finished ODs: bicycle %.1f mm / Sava %.3f mm\n', ...
    pk.bowdenFinishedOD_mm.bicycle_KEB_SL, ...
    pk.bowdenFinishedOD_mm.sava_C277PL);
assert(pk.stackTwoSheave_mm.L == 36.40, 'handoff L stack');
assert(pk.bowdenFinishedOD_mm.sava_C277PL == 7.747, ...
    'Sava FINISHED OD (not the bare casing OD)');

% ---- built-mech walk (vas_int rigid, if it has tackle) ---------------------
kin = fr_kinematics(C.osimStock);
fprintf('HWL: building fr_cases27 (read-only)...\n');
CASES = fr_cases27(C, kin);
idx = find(strcmp({CASES.group}, 'vas_int'), 1);
cs = CASES(idx);
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
d = struct('L0', cs.L0Seed, 'tendon', cs.tendonSeed, ...
    'seriesSplit', 0.5, 'uv', repmat([0, 0, 5], numel(cs.movable), 1));
[mech, ~] = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
rw = fr_hardwareLoads(C, mech, cs);
fprintf(['HWL: vas_int rigid build: family %s worst T %.1f N worst ' ...
    'beta %.1f deg R %.1f N 2T %.1f N -> ok %d\n'], rw.family, ...
    rw.tension_N, rad2deg(rw.wrapAngle_rad), rw.reaction_N, ...
    rw.reversing2T_N, rw.ok);
for i = 1:numel(rw.flagged)
    fprintf('HWL:   %s\n', rw.flagged{i});
end
% a no-tackle case must not crash
idxF = find(strcmp({CASES.group}, 'ext_hal'), 1);
csF = CASES(idxF);
qgF = struct('passIdx', 1, 'qList', {csF.passes{1}.qStructs});
dF = struct('L0', csF.L0Seed, 'tendon', csF.tendonSeed, ...
    'seriesSplit', 0.5, 'uv', repmat([0, 0, 5], numel(csF.movable), 1));
[mechF, ~] = fr_mechBuild(C, csF, dF, kin, 'rigid', qgF);
rwF = fr_hardwareLoads(C, mechF, csF);
fprintf('HWL: ext_hal (no tackle): note %s\n', rwF.note);

fprintf('CHECK_HARDWARELOADS PASS (%.1f s)\n', toc(T0));
end
