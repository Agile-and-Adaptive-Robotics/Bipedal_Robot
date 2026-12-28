import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/obj/fr_objective.m'
s = io.open(p, encoding='utf-8').read()
old_start = s.find('function margin = fr_fittingTipMargin')
old_end = s.find('\nend\n', old_start) + len('\nend\n')
new = '''function margin = fr_fittingTipMargin(C, cs, kin, meta) %#ok<INUSD>
% sleeve fitting tip (exit row + fitting length toward the crossing) must
% stay proximal of the ankle pivot plane in the tibia frame (+5 mm).
% The exit row is the last PROXIMAL row, so its assigned frame for the
% foot routes IS the tibia - the tip direction points from the exit
% toward the (transformed) crossing.
ankleY = -0.43;   % tibia_r_offset translation y (osim ankle_r)
exIdx = cs.cross(1) - 1;
margin = inf;
for p = 1:numel(cs.passes)
    qL = cs.passes{p}.qStructs;
    for i = 1:numel(qL)
        T1 = cs.passes{p}.T1(kin, qL{i});
        T2 = cs.passes{p}.T2(kin, qL{i});
        pExit = meta.loc(exIdx, :);            % proximal (tibia) frame
        pCross = fr_applyT(T2 * T1, meta.loc(cs.cross(1), :));
        d = pCross - pExit;
        d = d / max(norm(d), 1e-9);
        tip = pExit + d * C.fittingLength;
        margin = min(margin, tip(2) - ankleY - 0.005);
    end
end
end
'''
s = s[:old_start] + new + s[old_end:]
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('patched')
