function add_type_ii_spindle(b, Wl, Imax, pos)
% Type II spindle afferent as a masked subsystem: Isyn = clip(Wl*stretch, 0, Imax) in nA from a
% normalized length (0.5 at the equilibrium posture). It is the library's Ia spindle without the
% velocity term.
add_block('built-in/Subsystem', b, 'Position', pos);
add_block('simulink/Sources/In1', [b '/Length'], 'Position', [25 35 55 50]);
add_block('simulink/Math Operations/Gain', [b '/Wl'], 'Gain', 'Wl', 'Position', [85 30 125 55]);
add_block('simulink/Discontinuities/Saturation', [b '/Limit'], 'LowerLimit', '0', 'UpperLimit', 'Imax', 'Position', [150 30 190 55]);
add_block('simulink/Sinks/Out1', [b '/Isyn'], 'Position', [215 35 245 50]);
add_line(b, 'Length/1', 'Wl/1', 'autorouting', 'on'); add_line(b, 'Wl/1', 'Limit/1', 'autorouting', 'on');
add_line(b, 'Limit/1', 'Isyn/1', 'autorouting', 'on');
mask = Simulink.Mask.create(b); mask.Type = 'SNS II Muscle Spindle Afferent';
mask.addParameter('Type', 'edit', 'Name', 'Wl', 'Value', Wl, 'Prompt', 'Length weight (nA per unit normalized length)');
mask.addParameter('Type', 'edit', 'Name', 'Imax', 'Value', Imax, 'Prompt', 'Maximum current (nA)');
mask.Display = 'disp(''II spindle: I = clip(Wl*L, 0, Imax)'')';
mask.Description = 'Type II spindle afferent: Isyn = clip(Wl*stretch, 0, Imax) [nA]. The input is fiber length normalized by the optimal fiber length and centered so that it is 0.5 at the equilibrium posture. It carries no velocity term.';
end
