function arm_cells_at_rest(mdlName)
% Print every neuron voltage and sensory current of an arm model at several times (no model is saved).
here = 'D:/GitHub/Bipedal_Robot/Code/Matlab/SNS_Simscape/demos'; root = fileparts(here);
addpath(here, root);
load_system(fullfile(here, [mdlName '.slx']));
cleanup = onCleanup(@() close_system(mdlName, 0)); %#ok<NASGU>
neu = find_system(mdlName, 'SearchDepth', 1, 'ReferenceBlock', 'SNS_Library/NonSpikingNeuron');
sens = find_system(mdlName, 'SearchDepth', 1, 'Regexp', 'on', 'Name', '^(Ia|Ib|TypeIISpindle)_');
want = [cellfun(@(b) get_param(b, 'Name'), neu(:), 'UniformOutput', false); ...
        cellfun(@(b) get_param(b, 'Name'), sens(:), 'UniformOutput', false)]';
for i = 1:numel(want)
    dest = ['log_x' num2str(i)];
    add_block('simulink/Sinks/To Workspace', [mdlName '/' dest], 'VariableName', dest, 'SaveFormat', 'Timeseries');
    add_line(mdlName, get_param([mdlName '/' want{i}], 'PortHandles').Outport(1), get_param([mdlName '/' dest], 'PortHandles').Inport(1), 'autorouting', 'on');
end
for nm = {'Ia_biceps', 'Ib_biceps', 'TypeIISpindle_biceps', 'Ia_triceps', 'TypeIISpindle_triceps'}
    b = [mdlName '/' nm{1}];
    try
        ph = get_param(b, 'PortHandles');
        for j = 1:numel(ph.Inport)
            ln = get_param(ph.Inport(j), 'Line'); sh = get_param(ln, 'SrcPortHandle'); src = get_param(sh, 'Parent');
            msg = sprintf('INPUT %s/%d <- %s/%d (%s)', nm{1}, j, get_param(src, 'Name'), get_param(sh, 'PortNumber'), get_param(src, 'BlockType'));
            if isfield(get_param(src, 'ObjectParameters'), 'Gain'), msg = [msg ' Gain=' get_param(src, 'Gain')]; end
            if isfield(get_param(src, 'ObjectParameters'), 'Inputs'), msg = [msg ' Inputs=' get_param(src, 'Inputs')]; end
            disp(msg);
        end
        for p = {'Wl', 'Wv', 'Kf', 'Imax'}
            try, fprintf('   %s %s = %s\n', nm{1}, p{1}, get_param(b, p{1})); catch, end
        end
    catch e
        fprintf('   %s: %s\n', nm{1}, e.message);
    end
end
in = Simulink.SimulationInput(mdlName); in = in.setModelParameter('ReturnWorkspaceOutputs', 'on'); out = sim(in);
fprintf('%-20s %10s %10s %10s %10s %10s\n', 'signal', 't=0.2', 't=0.5', 't=2', 't=5', 't=9.99');
for i = 1:numel(want)
    ts = out.get(['log_x' num2str(i)]); t = ts.Time; v = double(ts.Data);
    fprintf('%-20s %+10.4f %+10.4f %+10.4f %+10.4f %+10.4f\n', want{i}, interp1(t, v, .2), interp1(t, v, .5), interp1(t, v, 2), interp1(t, v, 5), interp1(t, v, 9.99));
end
disp('ARM_CELLS_DONE');
end
