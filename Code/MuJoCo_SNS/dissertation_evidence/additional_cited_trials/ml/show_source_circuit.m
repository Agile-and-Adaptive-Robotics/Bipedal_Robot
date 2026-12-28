function show_source_circuit(template)
% Print the neurons and synapses of a saved six-cell circuit as the builder extracts them.
here = 'D:/GitHub/Bipedal_Robot/Code/Matlab/SNS_Simscape/demos';
load_system(fullfile(here, [template '.slx']));
blocks = find_system(template, 'SearchDepth', 1, 'Type', 'Block');
for i = 1:numel(blocks)
    b = blocks{i}; ref = get_param(b, 'ReferenceBlock');
    if strcmp(ref, 'SNS_Library/NonSpikingNeuron')
        fprintf('NEU %-14s Vrest=%s Gm=%s Cm=%s Thr=%s Slope=%s\n', get_param(b, 'Name'), get_param(b, 'Vrest'), ...
            get_param(b, 'Gm'), get_param(b, 'Cm'), get_param(b, 'Thr'), get_param(b, 'Slope'));
    elseif strcmp(ref, 'SNS_Library/NonSpikingSynapse')
        ports = get_param(b, 'PortHandles');
        src = get_param(get_param(ports.Inport(1), 'Line'), 'SrcBlockHandle');
        dst = get_param(get_param(ports.Outport(1), 'Line'), 'DstBlockHandle');
        fprintf('SYN %-22s %s -> %s | gmax=%s Esyn=%s ThrPre=%s SlopePre=%s\n', get_param(b, 'Name'), ...
            get_param(src, 'Name'), get_param(dst, 'Name'), get_param(b, 'gmax'), get_param(b, 'Esyn'), ...
            get_param(b, 'ThrPre'), get_param(b, 'SlopePre'));
    end
end
close_system(template, 0);
end
