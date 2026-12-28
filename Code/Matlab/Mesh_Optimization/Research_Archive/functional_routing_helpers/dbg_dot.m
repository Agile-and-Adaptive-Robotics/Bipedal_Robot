function dbg_dot()
s = struct('gain', [1, 1]);
fprintf('s.gain(1) = %g\n', s.gain(1));
t = struct('nPulleyBPA', [1, 1], 'tackleLineParts', [1, 1], 'gain', [1, 1]);
fprintf('t.gain(1) = %g\n', t.gain(1));
u(1) = struct('gain', [1, 1]);
u(2) = struct('gain', [1, 1]);
fprintf('u(1).gain(1) = %g\n', u(1).gain(1));
v = u(1);
fprintf('v.gain(1) = %g\n', v.gain(1));
end
