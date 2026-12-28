function bisectK(C, kin, overrides, opts)
%FR_CASES27 Build the 27 contract-driven campaign cases (run_0; v2 adds
% the optional per-group sizing overrides, see fr_applyCfg27).
%
% One case per target_contract.json group. Every case is contract-aligned:
% PASS 1 sweeps the contract's primaryDof over the actuator-map ROM table
% (knee passes use C.kneeRangeDeg [-120 0] deg - master item 6: no
% hyperextension - which overrides the stock-model table's +10 deg), so
% fr_targets and fr_objective score the contract's primary dof. A second
% pass adds the route's other crossed joint as constraint coverage (all
% hard constraints are evaluated over ALL passes; only pass 1 is scored).
%
% Row mechanics sets (documented per case in cs.note):
%   - ConditionalPathPoints are DROPPED from the mechanics row set
%     everywhere except the gas groups (med_gas/lat_gas keep their
%     condyle-wrap row FIXED, the gate-verified knee_bowden structure);
%     the declared conditional behavior stays implemented in fr_evalRoute
%     and is tracked per pose (stage-1 convention, gate check (c)).
%   - MovingPathPoints (rect_fem_r-P3, vas_lat_r-P5) are KEPT as
%     FIXED-TRACKED mechanics rows: seed location = fr_evalRoute's
%     declared location at the pass-1 MID pose, owning-body frame (the
%     stage-1 fixed-row convention with tracked behavior; README
%     limitation 2). They are never movable attachments.
%   - Sleeve = rows 1..cross(1)-1. Short routes (2 declared rows: trunk
%     x3, soleus, add_mag3, bifemsh, psoas-family hip cases with nProx=1)
%     carry the same zero-length-sleeve-in-grid convention as the
%     gate-passing wired trunk/hip cases (hardware at brackets; the bone
%     obstacle is vacuous over zero segments).
%
% Tackle policy (recorded per case):
%   wired-feasibility-exemplar overrides (gate-passed configs):
%     psoas/add_mag3/ercspn/med_gas -> G=2, family L.
%   ALL others: mechanical rule - G=2 family L iff the declared route's
%     pass-1 length range dML exceeds the single-BPA contraction band
%     kmaxF * restEst (restEst = boundary-taut seed estimate). This
%     REPLACES the wired sar demonstrator's no-tackle config, which was
%     penalty-dominated (f 10135 in the gate layering proof), with a
%     mechanically feasible one; documented here and in the manifest.
%
% nBPA = contract sizing n20_ceil_MIF_over_Fmax20; diameter '10' iff the
% contract's 10 mm screen passed, else '20'. The envelope/soft-overlap
% branch ring caps at 3 offsets (fr_bundleOffsets/fr_ringOffsets), so
% 4-branch groups (glut_max3, vas_int) under-represent one branch in the
% envelope - recorded machinery cap, later campaign item.
%
% Transform convention (gate-verified fr_chainT direction): T1 =
% fr_chainT(kin, q, childFrame, proxFrame) maps distal-row coords into
% the proximal (sleeve-side) frame; constant expr matrices re-express
% rows whose assigned frame differs from their owning body (built at the
% default pose, exact for the coordinates held constant in that pass).

tc = jsondecode(fileread(fullfile(C.targetsDir, 'target_contract.json')));
am = jsondecode(fileread(fullfile(C.repo, 'Code', 'Matlab', ...
    'Mesh_Optimization', 'Routing27_v2', 'actuator_map_27.json')));
% optional per-group sizing overrides (fr_sizingSearch winners): containers.Map
% group name -> struct('diaStr', '10'|'20', 'nBPA', n, 'family', 'L'|'M'|'S', ...
% 'gain', g). Absent/empty = the contract seeds (Ben 2026-11-04 item 4: the
% contract counts are search centers, never mandatory).
if nargin < 3
    overrides = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
if nargin < 4
    opts = struct();
end

caseCell = {};
for g = 1:numel(tc.groups)
    grp = tc.groups(g);
    cs = fr_buildOne27(C, kin, grp, am, overrides, opts);
    caseCell{end + 1} = cs;
end
CASES = caseCell{1};
for i = 2:numel(caseCell)
    CASES(i) = caseCell{i};
end
end

% ==========================================================================
function cs = fr_buildOne27(C, kin, grp, am, overrides, opts)
% Dispatch on the contract group id (explicit, deterministic). Each
% pattern builder derives its row/cross structure from the ACTUAL parsed
% route (never hardcoded row indices).

[~, im] = max(structfun(@(x) x, grp.sizing_data.per_muscle_Lmax_m));
seedMuscle = grp.stockMuscles{im};
% route source of record: the stock human model by default (optimization
% seeds); opts.routeFromRobotbody = true switches the seed geometry to
% gait2392_robotbody.osim's OWN path points -- the 2019-vintage robot
% routings, for the BASELINE comparison (Ben 2026-11-04). Connor-era
% frozen conditional artifacts in robotbody are handled by
% fr_activeRows27 (declared-range rows dropped from the mechanics row
% set, behavior tracked in fr_evalRoute), same as for stock routes.
if nargin < 6
    opts = struct();
end
routeSrc = C.osimStock;
if isfield(opts, 'routeFromRobotbody') && opts.routeFromRobotbody
    routeSrc = C.osimRobot;
end
route = fr_muscleroute(routeSrc, seedMuscle);
% case name of record = the contract group key (checkpoint filenames use it)
grp.name = grp.group;
diaStr = fr_diaStrOf(grp);
nBPA = grp.sizing_data.n20_ceil_MIF_over_Fmax20;

switch grp.map_id
    case {24, 25, 26, 27}   % glut_max3, add_mag3, iliacus, psoas
        cs = pbHip(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {1, 2, 3}          % ercspn, intobl, extobl
        cs = pbTrunk(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {4, 5, 6, 7, 8, 9} % bifemlh, semimem, sar, tfl, rect_fem, grac
        cs = pbBi(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {10, 11}           % bifemsh, vas_int
        cs = pbKneeMono(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {13, 14}           % med_gas, lat_gas
        cs = pbGas(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {12, 16}           % soleus, tib_ant
        cs = pbAnkleMono(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {15, 17, 18, 19}   % tib_post, per_brev, per_long, per_tert
        cs = pbSubtalar(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    case {20, 21, 22, 23}   % flex_dig, flex_hal, ext_dig, ext_hal
        cs = pbFoot(C, kin, grp, route, seedMuscle, diaStr, nBPA, am);
    otherwise
        error('fr_cases27:Map', 'unmapped contract group id %d', ...
            grp.map_id);
end
cs = fr_applyCfg27(cs, overrides);
cs = fr_finishCase27(C, kin, cs);
end

% ==========================================================================
function cs = fr_applyCfg27(cs, overrides)
% v2 sizing hook: apply a per-group config override AFTER the pattern
% builders and BEFORE fr_finishCase27 (the seed derivations in
% fr_finishCase27 use the FINAL txConfig gain and diameter). Unknown
% groups are ignored; absent fields keep the case's own values.
if isempty(overrides) || ~isa(overrides, 'containers.Map') ...
        || ~overrides.isKey(cs.name)
    return
end
ov = overrides(cs.name);
if isfield(ov, 'diaStr') && ~isempty(ov.diaStr)
    cs.diaStr = char(ov.diaStr);
    cs.diaNum = str2double(cs.diaStr);
end
if isfield(ov, 'nBPA') && ~isempty(ov.nBPA)
    cs.seed.nBPA = double(ov.nBPA);
end
fam = cs.txConfig.tackleFamily;
if strcmpi(fam, 'none'); fam = 'L'; end
if isfield(ov, 'family') && ~isempty(ov.family); fam = char(ov.family); end
g = NaN;
if isfield(cs, 'txConfig') && ~isempty(cs.txConfig.gain)
    g = max(cs.txConfig.gain);
end
if isfield(ov, 'gain') && ~isempty(ov.gain); g = double(ov.gain); end
if ~cs.hasTackle
    cs.txConfig = fr_txFor(false, cs.seed.nBPA, 'none');
else
    cs.txConfig = fr_txFor(true, cs.seed.nBPA, fam, g);
end
% optional DENSE verification grid (fr_verifyDense): resample every
% pass's sweep to ov.gridN cells BEFORE fr_fillQ27 runs in
% fr_finishCase27; targets are then resampled onto the dense grid by
% fr_targets' documented verification fallback
if isfield(ov, 'gridN') && ~isempty(ov.gridN)
    gn = round(double(ov.gridN));
    for p = 1:numel(cs.passes)
        th1o = cs.passes{p}.th1(:);
        th1n = linspace(min(th1o), max(th1o), gn)';
        cs.passes{p}.th1 = th1n';
        if isfield(cs.passes{p}, 'th2') && numel(cs.passes{p}.th2) == numel(th1o)
            cs.passes{p}.th2 = interp1(th1o, cs.passes{p}.th2(:), th1n, ...
                'linear', 'extrap')';
        end
    end
    cs.note = sprintf('%s | dense verification grid %d cells', cs.note, gn);
end
cs.note = sprintf('%s | sizing override applied: dia %s nBPA %d fam %s gain %g', ...
    cs.note, cs.diaStr, cs.seed.nBPA, fam, g);
end

% ============================== HIP ======================================
function cs = pbHip(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% pelvis rows proximal, femur rows distal, the HIP rides T1 about the hip
% pivot (fr_chainT composition, validated exact by fr_validateKin).
rows = fr_activeRows27(route);
nRows = numel(rows);
nProx = sum(cellfun(@(p) ~strcmp(p.body, 'femur_r'), rows));
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
cs.cross = [nProx + 1, nProx + 1];
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, ...
    fr_fixedTackle(grp.map_id));
cs.txConfig = fr_txFor(cs.hasTackle, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
dof = grp.primaryDof;
rg = romDeg(am, dof);
cs.passes{1} = fr_newPass27('hip_sweep', dof, '', ...
    degArr(rg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'femur_r', 'pelvis'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Pelvis_R', 30);       % origin
cs.movable(2) = fr_movable27(nRows, 'Femur', 30);      % insertion
if nRows >= 4
    cs.movable(3) = fr_movable27(2, 'Pelvis_R', 25);   % pelvis via (P2)
end
cs.spanKind = 'none';
cs.obstacleBones = {'Pelvis_R', 'Femur'};
cs.note = sprintf(['hip pattern; conditional rows dropped from the ' ...
    'mechanics row set (declared behavior in fr_evalRoute); tackle: %s'], ...
    fr_tackleNote(cs.hasTackle, fr_fixedTackle(grp.map_id)));
end

% ============================== TRUNK ====================================
function cs = pbTrunk(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% STOCK two-point pelvis->torso route (geometry_20261103 seed decision:
% the stock route, NOT the robotbody legacy loop); the BACK joint rides
% T1 = torso->pelvis.
rows = route.points;
nRows = numel(rows);
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
cs.cross = [nRows, nRows];
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, ...
    fr_fixedTackle(grp.map_id));
cs.txConfig = fr_txFor(cs.hasTackle, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];   % lumbar extension axis z (osim back joint)
rg = romDeg(am, 'lumbar_extension');
cs.passes{1} = fr_newPass27('lumbar_sweep', 'lumbar_extension', '', ...
    degArr(rg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'torso', 'pelvis'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Sacrum', 25);
cs.movable(2) = fr_movable27(nRows, 'Spine', 30);
cs.spanKind = 'none';
cs.obstacleBones = {'Sacrum', 'Spine'};
cs.note = sprintf(['trunk pattern; STOCK route seed (not the robotbody ' ...
    'legacy loop); tackle: %s'], ...
    fr_tackleNote(cs.hasTackle, fr_fixedTackle(grp.map_id)));
end

% ====================== THIGH BIARTICULAR =================================
function cs = pbBi(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% pelvis -> (femur) -> tibia biarticular; contract primary knee:
% pass 1 = knee sweep (both crossings at the knee, proximal rows held at
% the default hip), pass 2 = hip sweep (sar wired pass-A structure: femur
% rows stay femur-frame, tibia rows re-expressed in FEMUR at the default
% knee and ride T2*T1).
rows = fr_activeRows27(route);
rows = fr_fixMovingRows27(rows, route, kin, 'knee_angle_r');
nRows = numel(rows);
qDef = kin.qDefault;
XpelFem = fr_chainT(kin, qDef, 'femur_r', 'pelvis');  % femur -> pelvis
XfemTib = fr_chainT(kin, qDef, 'tibia_r', 'femur_r'); % tibia -> femur
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
firstTib = find(cellfun(@(p) strcmp(p.body, 'tibia_r'), rows), 1);
firstNonPelvis = find(cellfun(@(p) ~strcmp(p.body, 'pelvis'), rows), 1);
% pass 1 (knee, contract primary): prox rows re-expressed in PELVIS at
% the default hip (they do not move with the knee); cross1 = cross2 =
% first tibia row (used-row indexing).
cs.rowUse = {true(1, nRows), true(1, nRows)};
exprA = repmat({[]}, 1, nRows);
for r = 1:nRows
    if strcmp(rows{r}.body, 'femur_r')
        exprA{r} = XpelFem;
    end
end
cs.rowExpr = {exprA, repmat({[]}, 1, nRows)};
rowFrameA = cell(1, nRows);
rowFrameB = cell(1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    rowFrameA{r} = b;
    rowFrameB{r} = b;
    if strcmp(b, 'femur_r')
        rowFrameA{r} = 'pelvis';   % osim body name is pelvis (no _r)
    end
end
cs.rowFrame = {rowFrameA, rowFrameB};
cs.cross = [firstTib, firstTib];
cs.crossFor = {[firstTib, firstTib], [firstNonPelvis, nRows]};
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, []);
cs.txConfig = fr_txFor(cs.hasTackle, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
krg = C.kneeRangeDeg;
hrg = romDeg(am, 'hip_flexion_r');
cs.passes{1} = fr_newPass27('knee_sweep', 'knee_angle_r', '', ...
    degArr(krg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'tibia_r', 'pelvis'), @(k, q) eye(4));
cs.passes{2} = fr_newPass27('hip_sweep', 'hip_flexion_r', '', ...
    degArr(hrg, 7), zeros(1, 7), ...
    @(k, q) fr_chainT(k, q, 'femur_r', 'pelvis'), ...
    fr_constT(XfemTib));
% movables: origin, first-distal guide (femur via or distal anchor),
% insertion
cs.movable(1) = fr_movable27(1, 'Pelvis_R', 25);          % origin
if numel(rows) >= 2 && strcmp(rows{2}.body, 'femur_r')
    cs.movable(2) = fr_movable27(2, 'Femur', 25);         % femoral via
elseif numel(rows) >= 2
    cs.movable(2) = fr_movable27(2, 'Tibia', 25);         % distal anchor
end
cs.movable(end + 1) = fr_movable27(nRows, 'Tibia', 25);   % insertion
cs.spanKind = 'knee';
cs.obstacleBones = {'Pelvis_R', 'Femur'};
cs.envelopePassIdx = 1;
cs.note = sprintf(['thigh bi pattern; contract primary knee (pass 1), ' ...
    'hip coverage pass 2; conditional rows dropped, moving rows ' ...
    'fixed-tracked at the pass-1 mid pose; tackle: %s'], ...
    fr_tackleNote(cs.hasTackle, []));
end

% ======================== KNEE MONO (femur->tibia) ========================
function cs = pbKneeMono(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% vas_int / bifemsh: femur sleeve rows, tibia insertion; knee rides T1.
% The vasti's MOVING patellar-tendon insertion row is fixed-tracked.
rows = fr_activeRows27(route);
rows = fr_fixMovingRows27(rows, route, kin, 'knee_angle_r');
nRows = numel(rows);
nProx = sum(cellfun(@(p) ~strcmp(p.body, 'tibia_r'), rows));
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
cs.cross = [nProx + 1, nProx + 1];
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, []);
cs.txConfig = fr_txFor(cs.hasTackle, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
krg = C.kneeRangeDeg;
cs.passes{1} = fr_newPass27('knee_sweep', 'knee_angle_r', '', ...
    degArr(krg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'tibia_r', 'femur_r'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Femur', 30);           % origin
cs.movable(end + 1) = fr_movable27(nRows, 'Tibia', 25); % insertion
if nRows >= 3
    % guide row 2: cloud matches the row's owning body (femur rows ->
    % Femur cloud; a distal tibia row -> Tibia cloud)
    if strcmp(rows{2}.body, 'femur_r')
        cs.movable(end + 1) = fr_movable27(2, 'Femur', 25);
    else
        cs.movable(end + 1) = fr_movable27(2, 'Tibia', 25);
    end
end
cs.spanKind = 'knee';
cs.obstacleBones = {'Femur', 'Tibia'};
cs.note = sprintf(['knee-mono pattern; conditional rows dropped, ' ...
    'moving rows fixed-tracked at the pass-1 mid pose; tackle: %s'], ...
    fr_tackleNote(cs.hasTackle, []));
end

% ==================== GAS (femur->calcn, knee+ankle) ======================
function cs = pbGas(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% med_gas/lat_gas: ALL declared rows kept (the condyle-wrap conditional
% row stays as a FIXED sleeve row, the gate-verified knee_bowden
% structure). Contract primary ankle: pass 1 ankle sweep (femur sleeve
% stationary, calcn insertion in TALUS frame rides T1 through the
% default knee), pass 2 = the wired knee case verbatim (insertion in
% TIBIA frame, knee rides T1).
rows = route.points;
nRows = numel(rows);
qDef = kin.qDefault;
XtalCalcn = fr_chainT(kin, qDef, 'calcn_r', 'talus_r'); % calcn -> talus
XtibCalcn = fr_chainT(kin, qDef, 'calcn_r', 'tibia_r'); % calcn -> tibia
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
cs.cross = [3, 3];
cs.rowUse = {true(1, nRows), true(1, nRows)};
exprA = repmat({[]}, 1, nRows);
exprB = repmat({[]}, 1, nRows);
for r = 1:nRows
    if strcmp(rows{r}.body, 'calcn_r')
        exprA{r} = XtalCalcn;
        exprB{r} = XtibCalcn;
    end
end
cs.rowExpr = {exprA, exprB};
rowFrameA = cell(1, nRows);
rowFrameB = cell(1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    rowFrameA{r} = b;
    rowFrameB{r} = b;
    if strcmp(b, 'calcn_r')
        rowFrameA{r} = 'talus_r';
        rowFrameB{r} = 'tibia_r';
    end
end
cs.rowFrame = {rowFrameA, rowFrameB};
cs.crossFor = {[nRows, nRows], [nRows, nRows]};
cs.hasTackle = true;   % wired knee_bowden exemplar (G=2, family L)
cs.txConfig = fr_txFor(true, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
arg = romDeg(am, 'ankle_angle_r');
krg = C.kneeRangeDeg;
cs.passes{1} = fr_newPass27('ankle_sweep', 'ankle_angle_r', '', ...
    degArr(arg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'talus_r', 'femur_r'), @(k, q) eye(4));
cs.passes{2} = fr_newPass27('knee_sweep', 'knee_angle_r', '', ...
    degArr(krg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'tibia_r', 'femur_r'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Femur', 30);          % origin
cs.movable(2) = fr_movable27(nRows, 'Calcaneus', 20);  % insertion
cs.spanKind = 'knee';
cs.obstacleBones = {'Femur', 'Tibia'};
cs.note = sprintf(['gas pattern; ALL rows kept (condyle conditional ' ...
    'row FIXED, tracked behavior; gate knee_bowden structure); pass 1 ' ...
    'contract primary ankle, pass 2 knee; tackle G=2 L (wired)']);
end

% ==================== ANKLE MONO (tibia->calcn) ===========================
function cs = pbAnkleMono(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% soleus / tib_ant: tibia sleeve rows stationary during the ankle sweep;
% calcn insertion in TALUS frame rides T1 (subtalar at default).
rows = route.points;
nRows = numel(rows);
qDef = kin.qDefault;
XtalCalcn = fr_chainT(kin, qDef, 'calcn_r', 'talus_r');
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
nProx = sum(cellfun(@(p) ~any(strcmp(p.body, ...
    {'calcn_r', 'talus_r', 'toes_r'})), rows));
cs.cross = [nProx + 1, nProx + 1];
cs.rowUse = {true(1, nRows)};
exprA = repmat({[]}, 1, nRows);
for r = 1:nRows
    if strcmp(rows{r}.body, 'calcn_r')
        exprA{r} = XtalCalcn;
    end
end
cs.rowExpr = {exprA};
rowFrameA = cell(1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    rowFrameA{r} = b;
    if strcmp(b, 'calcn_r')
        rowFrameA{r} = 'talus_r';
    end
end
cs.rowFrame = {rowFrameA};
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, []);
cs.txConfig = fr_txFor(cs.hasTackle, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
arg = romDeg(am, 'ankle_angle_r');
cs.passes{1} = fr_newPass27('ankle_sweep', 'ankle_angle_r', '', ...
    degArr(arg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'talus_r', 'tibia_r'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Tibia', 25);            % origin
cs.movable(end + 1) = fr_movable27(nRows, 'Calcaneus', 20); % insertion
cs.spanKind = 'foot';
cs.obstacleBones = {'Tibia'};
cs.footTipRule = true;
cs.note = sprintf(['ankle-mono pattern; calcn rows in talus frame ' ...
    '(subtalar at default); tackle: %s'], fr_tackleNote(cs.hasTackle, []));
end

% ==================== SUBTALAR (tibia->calcn) =============================
function cs = pbSubtalar(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% tib_post / per_* : tibia sleeve rows; calcn insertion rows; contract
% primary subtalar (calcn rows ride T1 = tibia<-calcn); pass 2 ankle
% coverage (calcn rows re-expressed in TALUS at the default subtalar).
rows = route.points;
nRows = numel(rows);
qDef = kin.qDefault;
XtalCalcn = fr_chainT(kin, qDef, 'calcn_r', 'talus_r');
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
nProx = sum(cellfun(@(p) ~any(strcmp(p.body, ...
    {'calcn_r', 'talus_r', 'toes_r'})), rows));
cs.cross = [nProx + 1, nProx + 1];
cs.rowUse = {true(1, nRows), true(1, nRows)};
exprA = repmat({[]}, 1, nRows);
exprB = repmat({[]}, 1, nRows);
for r = 1:nRows
    if strcmp(rows{r}.body, 'calcn_r')
        exprB{r} = XtalCalcn;
    end
end
cs.rowExpr = {exprA, exprB};
rowFrameA = cell(1, nRows);
rowFrameB = cell(1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    rowFrameA{r} = b;
    rowFrameB{r} = b;
    if strcmp(b, 'calcn_r')
        rowFrameB{r} = 'talus_r';
    end
end
cs.rowFrame = {rowFrameA, rowFrameB};
cs.crossFor = {[nProx + 1, nProx + 1], [nProx + 1, nProx + 1]};
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, []);
cs.txConfig = fr_txFor(cs.hasTackle, nBPA, 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
srg = romDeg(am, 'subtalar_angle_r');
arg = romDeg(am, 'ankle_angle_r');
cs.passes{1} = fr_newPass27('subtalar_sweep', 'subtalar_angle_r', '', ...
    degArr(srg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'calcn_r', 'tibia_r'), @(k, q) eye(4));
cs.passes{2} = fr_newPass27('ankle_sweep', 'ankle_angle_r', '', ...
    degArr(arg, 7), zeros(1, 7), ...
    @(k, q) fr_chainT(k, q, 'talus_r', 'tibia_r'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Tibia', 25);              % origin
cs.movable(end + 1) = fr_movable27(nRows, 'Calcaneus', 20); % insertion
cs.spanKind = 'foot';
cs.obstacleBones = {'Tibia'};
cs.footTipRule = true;
cs.note = sprintf(['subtalar pattern; pass 1 contract primary ' ...
    'subtalar, pass 2 ankle coverage; tackle: %s'], ...
    fr_tackleNote(cs.hasTackle, []));
end

% ==================== FOOT MTP (tibia->toes) ==============================
function cs = pbFoot(C, kin, grp, route, seedMuscle, diaStr, nBPA, am)
% ext_hal family: contract primary MTP: pass 1 mtp sweep (tibia sleeve +
% toes insertion; calcn guide rows DROPPED from the pass-1 mechanics row
% set - tendon guides, not sleeve hardware, wired ext_hal precedent);
% pass 2 ankle sweep (all rows, calcn+toes in talus frame).
rows = route.points;
nRows = numel(rows);
qDef = kin.qDefault;
XtalCalcn = fr_chainT(kin, qDef, 'calcn_r', 'talus_r');
XtalToes = fr_chainT(kin, qDef, 'toes_r', 'talus_r');
cs = fr_newCase27(grp.name, grp.group, grp.map_id, grp.stockMuscles, ...
    diaStr, nBPA, rows, grp.region);
nTib = sum(cellfun(@(p) strcmp(p.body, 'tibia_r'), rows));
maskA = false(1, nRows);
maskB = true(1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    maskA(r) = strcmp(b, 'tibia_r') || strcmp(b, 'toes_r');
end
cs.rowUse = {maskA, maskB};
exprA = repmat({[]}, 1, nRows);
exprB = repmat({[]}, 1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    if strcmp(b, 'calcn_r')
        exprB{r} = XtalCalcn;
    elseif strcmp(b, 'toes_r')
        exprB{r} = XtalToes;
    end
end
cs.rowExpr = {exprA, exprB};
rowFrameA = cell(1, nRows);
rowFrameB = cell(1, nRows);
for r = 1:nRows
    b = rows{r}.body;
    rowFrameA{r} = b;
    rowFrameB{r} = b;
    if strcmp(b, 'calcn_r') || strcmp(b, 'toes_r')
        rowFrameB{r} = 'talus_r';
    end
end
cs.rowFrame = {rowFrameA, rowFrameB};
nToes = sum(cellfun(@(p) strcmp(p.body, 'toes_r'), rows));
cs.cross = [nTib + 1, nTib + 1];
cs.crossFor = {[nTib + 1, nTib + 1], [nTib + 1, nTib + 1]};
cs.hasTackle = fr_tackleDecision(C, grp, route, kin, am, diaStr, []);
cs.txConfig = struct();
cfg = fr_txFor(cs.hasTackle, nBPA, 'none');
cfg.routingMode = {'bowden', 'moving_via'};   % wired foot structure
cs.txConfig = cfg;
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
mrg = romDeg(am, 'mtp_angle_r');
arg = romDeg(am, 'ankle_angle_r');
cs.passes{1} = fr_newPass27('mtp_sweep', 'mtp_angle_r', '', ...
    degArr(mrg, 9), zeros(1, 9), ...
    @(k, q) fr_chainT(k, q, 'toes_r', 'tibia_r'), @(k, q) eye(4));
cs.passes{2} = fr_newPass27('ankle_sweep', 'ankle_angle_r', '', ...
    degArr(arg, 7), zeros(1, 7), ...
    @(k, q) fr_chainT(k, q, 'talus_r', 'tibia_r'), @(k, q) eye(4));
cs.movable(1) = fr_movable27(1, 'Tibia', 25);            % origin
if nTib >= 2
    cs.movable(2) = fr_movable27(2, 'Tibia', 25);        % distal sleeve anchor
end
cs.movable(end + 1) = fr_movable27(nRows, 'Toes', 15);   % insertion
cs.spanKind = 'foot';
cs.obstacleBones = {'Tibia'};
cs.footTipRule = true;
cs.envelopePassIdx = 1;
cs.note = sprintf(['foot mtp pattern; pass 1 contract primary mtp ' ...
    '(calcn guide rows dropped: tendon guides, not sleeve hardware); ' ...
    'pass 2 ankle coverage, all rows in talus frame; tackle: %s'], ...
    fr_tackleNote(cs.hasTackle, []));
end

% ==========================================================================
% finish (the gate-verified fr_finishCase pipeline, contract-aligned)
function cs = fr_finishCase27(C, kin, cs)
nRows = cs.nRows;
if ~isfield(cs, 'rowUse') || isempty(cs.rowUse)
    cs.rowUse = {true(1, nRows)};
    cs.rowExpr = {repmat({[]}, 1, nRows)};
end
if ~isfield(cs, 'rowFrame') || isempty(cs.rowFrame)
    cs.rowFrame = {};
    for p = 1:numel(cs.rowUse)
        rf = cell(1, nRows);
        for r = 1:nRows
            rf{r} = cs.rows{r}.body;
        end
        cs.rowFrame{p} = rf;
    end
end
if ~isfield(cs, 'crossFor') || isempty(cs.crossFor)
    cs.crossFor = {cs.cross};
end
if ~isfield(cs, 'secondaryCrossing')
    cs.secondaryCrossing = 0;
end
% bundleSpread (Ben 2026-11-04: "build 2 or 3 different vastus muscles
% that can each take a load of the combined vastus force and reduce
% deformation"): multi-BPA groups spread their branch ring into distinct
% corridors instead of one tight bundle -- each branch behaves as its own
% vastus unit; soft overlap still governs collisions.
if cs.groupMapId == 11 || cs.groupMapId == 24 || cs.groupMapId == 25
    cs.bundleSpread = 2.5;
end
for p = 1:numel(cs.passes)
    cs.passes{p} = fr_fillQ27(kin, cs.passes{p});
end
cs.rowOwning = cell(1, nRows);
cs.seedLoc = zeros(nRows, 3);
for r = 1:nRows
    cs.rowOwning{r} = cs.rows{r}.body;
    cs.seedLoc(r, :) = cs.rows{r}.loc;
end
% centerline-safe seed (Ben 2026-11-04: "add_mag3 should not cross
% centerline"): the add_mag3 femur-side seed crosses z=0 at high hip
% adduction. Search small offsets in the owning-body frame and keep the
% first whose worst-pose z_pelvis margin is >= 2 mm; the patch below then
% builds from the corrected seed.
if cs.groupMapId == 25
    qLz = cs.passes{1}.qStructs;
    fzRow = NaN;
    for m = 1:numel(cs.movable)
        if ~strcmpi(cs.rowOwning{cs.movable(m).row}, 'pelvis') ...
                && ~strcmpi(cs.rowOwning{cs.movable(m).row}, 'sacrum') ...
                && ~strcmpi(cs.rowOwning{cs.movable(m).row}, 'spine')
            fzRow = cs.movable(m).row;
        end
    end
    if ~isnan(fzRow)
        p0 = cs.seedLoc(fzRow, :);
        bestZ = -inf;
        bestP = p0;
        for ax = 1:3
            for sgn = [-1, 1]
                for dmm = [5, 10, 15, 20]
                    cand = p0;
                    cand(ax) = cand(ax) + sgn * dmm / 1000;
                    zminC = inf;
                    for i2 = 1:numel(qLz)
                        Tz = fr_chainT(kin, qLz{i2}, 'femur_r', 'pelvis');
                        zc = Tz(1:3, 1:3) * cand(:) + Tz(1:3, 4);
                        zminC = min(zminC, zc(3));
                    end
                    if zminC > bestZ
                        bestZ = zminC;
                        bestP = cand;
                    end
                end
            end
        end
        cs.rows{fzRow}.loc = bestP;
        cs.seedLoc(fzRow, :) = bestP;
        fprintf('FR_CASES27: add_mag3 femur seed recentered for z>=0 ' ...
            '(min margin %.1f mm, offset %.1f mm)\n', bestZ * 1000, ...
            norm(bestP - p0) * 1000);
    end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end
end