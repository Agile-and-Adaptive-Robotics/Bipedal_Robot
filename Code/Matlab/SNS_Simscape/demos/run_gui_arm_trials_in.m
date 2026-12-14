function run_gui_arm_trials_in(outputFolder)
% Compare the pneumatic arm with the interneuron circuit with reflexes on and off.
% Same signals and timing as run_gui_arm_trials.
here = fileparts(mfilename('fullpath')); addpath(here, fileparts(here));
if ~isfolder(outputFolder), mkdir(outputFolder); end
signals = {'th', 'mCup', 'F_bi', 'F_tri', 'A_bi', 'A_tri', 'V_MN_bi', 'V_MN_tri', 'P_bi'};
mdl = 'ArmReflexGUI_Interneurons'; load_system(fullfile(here, [mdl '.slx']));
cleanup = onCleanup(@() close_system(mdl, 0)); %#ok<NASGU>
syn = find_system(mdl, 'SearchDepth', 1, 'Regexp', 'on', 'Name', '^syn_'); assert(numel(syn) == 16);
for enabled = [1 0]
    in = Simulink.SimulationInput(mdl); in = in.setModelParameter('ReturnWorkspaceOutputs', 'on');
    if ~enabled
        % Same feedback-off state as the saved demonstration: no synapses, tonic currents unchanged.
        for i = 1:numel(syn), in = in.setBlockParameter(syn{i}, 'gmax', '0'); end
    end
    tic; out = sim(in); wallSeconds = toc; time = (0:.005:10).'; samples = zeros(numel(time), numel(signals));
    for i = 1:numel(signals)
        ts = out.get(['log_' signals{i}]); [knots, ix] = unique(ts.Time, 'last');
        samples(:, i) = interp1(knots, ts.Data(ix), time); assert(all(isfinite(samples(:, i))));
    end
    label = 'gui'; tag = sprintf('arm_%s_%d', label, enabled);
    save(fullfile(outputFolder, [tag '.mat']), 'time', 'samples', 'signals', 'label', 'enabled', 'wallSeconds', '-v7');
    fprintf('Arm IN feedback %d: sag %.6f degrees; biceps %.6f, triceps %.6f N.\n', enabled, rad2deg(samples(end, 1)), samples(end, 3), samples(end, 4));
end
end
