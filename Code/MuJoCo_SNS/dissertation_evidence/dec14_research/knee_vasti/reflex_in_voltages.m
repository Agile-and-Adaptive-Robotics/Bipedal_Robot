function volt = reflex_in_voltages()
% Resting membrane voltages of the 18 cells of the knee circuit with interneurons, in mV.
% Ia and type II afferents receive 3 nA through 0.4 uS; the interneurons are matched relays of
% their afferents and hold the same voltage; Ib follows each equilibrium force; the motor
% neurons sit at the voltage of 12 % activation.
root = fileparts(mfilename('fullpath'));
j = jsondecode(fileread(fullfile(root, 'gait2392_reflex_geometry.json')));
eq = j.opensim_equilibria; q = eq([eq.angle] == 45 & [eq.activation] == 0.12);
ef = mean([q(startsWith({q.muscle},'vas_')).force_N]); assert(ef*.02<10); ff = q(strcmp({q.muscle}, 'bifemsh_r')).force_N;
ia = -52 + 3 / .4; v0 = -45 + 10 * .12;
volt = struct('MN_VM', v0, 'MN_VL', v0, 'MN_VI', v0, 'MN_flex', v0, 'SN_Ia_ext', ia, 'SN_Ia_flex', ia, 'SN_II_ext', ia, 'SN_II_flex', ia, ...
    'IaIN_ext', ia, 'IaIN_flex', ia, 'II_E_ext', ia, 'II_E_flex', ia, 'II_I_ext', ia, 'II_I_flex', ia, ...
    'IbIN_ext', ia, 'IbIN_flex', ia, 'SN_Ib_ext', -52 + min(10, ef * .020) / .4, 'SN_Ib_flex', -52 + min(10, ff * .0222) / .4);
end
