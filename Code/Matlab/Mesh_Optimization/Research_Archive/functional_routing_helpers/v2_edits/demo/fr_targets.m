function target = fr_targets(C, kin, cs)
%FR_TARGETS Human target torque curve for one group (v2, 2026-11-04).
%
% v2 (Ben directive item 2): the target of record is the SIGNED, PER-POSE
% torque curve built by the targets_v2 pipeline from the STOCK human model
% (targets_v2/signed_targets.mat, loader fr_loadSignedTargets): per grid
% cell, tau = SUM over constituent muscles of F_m(q) * r_m(q) with the
% model's OWN active force-length behavior - NOT a constant-Fmax moment-arm
% curve, not a constant torque, and not a sum of separate peaks.
%
% fr_loadSignedTargets validates the cell count and the swept coordinate
% against the case and errors loudly on mismatch. There is NO silent
% fallback to the stage-1 constant-Fmax construction: if targets_v2 is
% missing, this function ERRORS with instructions.

qList = cs.passes{1}.qStructs;
coord = cs.passes{1}.sweptCoord;
tgtDir = fullfile(C.targetsDir, '..', 'campaign_20261103', ...
    'targets_v2');
matFile = fullfile(C.camp, 'targets_v2', 'signed_targets.mat');
if ~exist(matFile, 'file')
    error('fr_targets:noSignedTargets', ...
        ['targets_v2/signed_targets.mat is missing - run the ' ...
        'targets_v2 pipeline (build_signed_targets.py) first; the ' ...
        'stage-1 constant-Fmax target construction is NOT an ' ...
        'acceptable fallback (Ben 2026-11-04 item 2)']);
end
target = fr_loadSignedTargets(C, cs, kin, qList, coord);
target.qList = qList;
target.peakAbs = max(abs(target.tau));
% informational: contract mifN (stock group sum basis)
tc = jsondecode(fileread(fullfile(C.targetsDir, 'target_contract.json')));
target.contractMifN = NaN;
target.mapId = cs.groupMapId;
for g = 1:numel(tc.groups)
    if tc.groups(g).map_id == cs.groupMapId
        target.contractMifN = tc.groups(g).mifN;
    end
end
target.peakVsContractPct = 100 * (target.peakAbs / ...
    max(target.contractMifN, eps) - 1);
% provenance marker consumed by the reports
target.source = 'targets_v2 signed per-pose (stock model, force-length modulated)';
end
