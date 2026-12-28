function sns_build_gui_arm_in(outputFolder)
% Couple the pneumatic arm to the GUI-built circuit with Di Russo's interneurons (14 cells,
% 16 synapses). External mechanical, sensory, and logging blocks are copied from the original
% demonstration, as in sns_build_gui_arm, and the tonic currents are not changed. A type II
% spindle afferent is added on each side from the same length signal that drives the Ia spindle.
% The arm's afferents switch between silent and fully open (their synapse window is 0.5 mV wide),
% so the interneurons are built in 'pass' mode: each passes its afferent's state at the same
% afferent voltage (reflex_dirusso_network).
here = fileparts(mfilename('fullpath'));
if nargin < 1, outputFolder = fullfile(tempdir, 'sns_gui_loaded_arm_in'); end
source = 'BeerCupReflexDemo';
[mdl, ~, ~] = reflex_dirusso_network(source, 'ArmReflexGUI_Interneurons', outputFolder, struct(), 'pass');
old = find_system(source, 'SearchDepth', 1, 'Type', 'Block');
for i = 1:numel(old)
    name = get_param(old{i}, 'Name'); ref = get_param(old{i}, 'ReferenceBlock');
    if ismember(ref, {'SNS_Library/NonSpikingSynapse', 'SNS_Library/NonSpikingNeuron'}), continue; end
    add_block(old{i}, [mdl '/' name]);
end
for i = 1:numel(old)
    dest = old{i}; name = get_param(dest, 'Name'); ref = get_param(dest, 'ReferenceBlock');
    if strcmp(ref, 'SNS_Library/NonSpikingSynapse'), continue; end
    p = get_param(dest, 'PortHandles');
    for j = 1:numel(p.Inport)
        ln = get_param(p.Inport(j), 'Line'); if ln < 0, continue; end
        sh = get_param(ln, 'SrcPortHandle'); sb = get_param(sh, 'Parent');
        if strcmp(get_param(sb, 'ReferenceBlock'), 'SNS_Library/NonSpikingSynapse'), continue; end
        src = sprintf('%s/%d', get_param(sb, 'Name'), get_param(sh, 'PortNumber'));
        add_line(mdl, src, sprintf('%s/%d', name, j), 'autorouting', 'on');
    end
end
% Type II spindle on each side, driven by the length input of the Ia spindle.
for pair = {'bi', 'biceps'; 'tri', 'triceps'}'
    ia = [mdl '/Ia_' pair{2}]; ii = [mdl '/TypeIISpindle_' pair{2}];
    ph = get_param(ia, 'PortHandles'); ln = get_param(ph.Inport(1), 'Line'); sh = get_param(ln, 'SrcPortHandle');
    src = sprintf('%s/%d', get_param(get_param(sh, 'Parent'), 'Name'), get_param(sh, 'PortNumber'));
    pos = get_param(ia, 'Position'); pos = [pos(1) pos(4) + 10 pos(3) pos(4) + 72];
    add_type_ii_spindle(ii, get_param(ia, 'Wl'), get_param(ia, 'Imax'), pos);
    pi = get_param(ii, 'PortHandles');
    add_line(mdl, sh, pi.Inport(1), 'autorouting', 'on');
    add_line(mdl, pi.Outport(1), get_param([mdl '/SN_II_' pair{1}], 'PortHandles').Inport(1), 'autorouting', 'on');
end
% The two tonic currents (desc_bi, desc_tri) stay as in the saved demonstration, so that its
% feedback-off trial is reproduced exactly and the feedback-on trial shows only what the added
% pathways do.
set_param(mdl, 'SolverType', 'Variable-step', 'Solver', get_param(source, 'Solver'), ...
    'PreLoadFcn', get_param(source, 'PreLoadFcn'), 'StopTime', get_param(source, 'StopTime'), ...
    'RelTol', get_param(source, 'RelTol'), 'AbsTol', get_param(source, 'AbsTol'), ...
    'MaxStep', get_param(source, 'MaxStep'), 'UnconnectedOutputMsg', 'none', 'UnconnectedInputMsg', 'none', ...
    'Description', 'GUI-built circuit with Ia and type II interneurons: stretch, force, and reciprocal feedback from the biceps and triceps sides, coupled to a pneumatic elbow resisting an increasing cup load.');
save_system(mdl, fullfile(here, [mdl '.slx'])); close_system(mdl, 0); close_system(source, 0);
end
