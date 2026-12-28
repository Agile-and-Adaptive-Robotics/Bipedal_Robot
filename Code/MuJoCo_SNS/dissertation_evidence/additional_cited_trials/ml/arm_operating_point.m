function arm_operating_point
% Resting voltages of the arm reflex cells and the sources of the spindle inputs (no model is saved).
here = 'D:/GitHub/Bipedal_Robot/Code/Matlab/SNS_Simscape/demos'; root = fileparts(here);
addpath(here, root);
mdl = 'ArmReflexGUI'; load_system(fullfile(here, [mdl '.slx']));
cleanup = onCleanup(@() close_system(mdl, 0)); %#ok<NASGU>
top = find_system(mdl, 'SearchDepth', 1, 'Type', 'Block');
for i = 2:numel(top)
    ref = get_param(top{i}, 'ReferenceBlock');
    fprintf('TOP %-28s %-12s %s\n', get_param(top{i}, 'Name'), get_param(top{i}, 'BlockType'), ref);
end
ia = find_system(mdl, 'SearchDepth', 1, 'ReferenceBlock', 'SNS_Library/IaMuscleSpindle');
ib = find_system(mdl, 'SearchDepth', 1, 'ReferenceBlock', 'SNS_Library/IbGolgiTendon');
want = [{'SN_Ia_bi', 'SN_Ia_tri', 'SN_Ib_bi', 'SN_Ib_tri'}, cellfun(@(b) get_param(b, 'Name'), [ia(:); ib(:)], 'UniformOutput', false)'];
for i = 1:numel(want)
    dest = ['log_x' num2str(i)];
    add_block('simulink/Sinks/To Workspace', [mdl '/' dest], 'VariableName', dest, 'SaveFormat', 'Timeseries');
    add_line(mdl, [want{i} '/1'], [dest '/1'], 'autorouting', 'on');
end
for k = 1:numel(ia)
    ph = get_param(ia{k}, 'PortHandles'); ln = get_param(ph.Outport(1), 'Line'); sh = get_param(ln, 'SrcPortHandle'); src = get_param(sh, 'Parent');
    fprintf('Input of %s/1 comes from %s/%d (%s)\n', get_param(ia{k}, 'Name'), get_param(src, 'Name'), get_param(sh, 'PortNumber'), get_param(src, 'BlockType'));
    gp = get_param(src, 'ObjectParameters');
    if isfield(gp, 'Gain'), fprintf('   its Gain = %s\n', get_param(src, 'Gain')); end
    if isfield(gp, 'Inputs'), fprintf('   its inputs: %s\n', get_param(src, 'Inputs')); end
    for p = {'Wl', 'Wv', 'Imax'}
        try, fprintf('   %s = %s\n', p{1}, get_param(ia{k}, p{1})); catch, end
    end
end
for b = {'MN_biceps', 'MN_triceps'}
    ph = get_param([mdl '/' b{1}], 'PortHandles'); ln = get_param(ph.Inport(1), 'Line');
    if ln > 0
        fprintf('Input of %s comes from %s\n', b{1}, get_param(get_param(get_param(ln, 'SrcPortHandle'), 'Parent'), 'Name'));
    else
        fprintf('Input of %s is unconnected\n', b{1});
    end
end
in = Simulink.SimulationInput(mdl); in = in.setModelParameter('ReturnWorkspaceOutputs', 'on'); out = sim(in);
for i = 1:numel(want)
    ts = out.get(['log_x' num2str(i)]); t = ts.Time; v = double(ts.Data);
    fprintf('%-12s t=0: %+.5f  t=0.5: %+.5f  t=5: %+.5f  t=9.99: %+.5f  min %+.5f  max %+.5f\n', want{i}, ...
        interp1(t, v, 0), interp1(t, v, .5), interp1(t, v, 5), interp1(t, v, 9.99), min(v), max(v));
end
for s = {'V_MN_bi', 'V_MN_tri', 'A_bi', 'A_tri'}
    ts = out.get(['log_' s{1}]); t = ts.Time; v = double(ts.Data);
    fprintf('%-12s t=0: %+.5f  t=0.5: %+.5f  t=5: %+.5f  t=9.99: %+.5f  min %+.5f  max %+.5f\n', s{1}, ...
        interp1(t, v, 0), interp1(t, v, .5), interp1(t, v, 5), interp1(t, v, 9.99), min(v), max(v));
end
disp('ARM_OPERATING_POINT_DONE');
end
