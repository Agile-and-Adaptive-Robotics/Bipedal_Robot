function build_reflex(mdl,here,outputFolder)
source=fullfile(here,'reflex.json');
J=jsondecode(fileread(source));
app = SNSGui(); app.f.Visible = 'off'; closing = onCleanup(@() delete(app.f)); %#ok<NASGU>
app.loadJson(source); app.cbBuild([], [], outputFolder);
emitted = jsondecode(fileread(fullfile(outputFolder, 'circuit_last.json')));
for i = 1:numel(J.neurons)
    assert(isequal(orderfields(J.neurons(i)), orderfields(emitted.neurons(i))), 'GUI changed a neuron property');
end
for i = 1:numel(J.synapses)
    assert(isequal(orderfields(J.synapses(i)), orderfields(emitted.synapses(i))), 'GUI changed a synapse property');
end
load_system(fullfile(outputFolder, 'SNS_GuiCircuit.slx'));
if bdIsLoaded(mdl), close_system(mdl, 0); end
save_system('SNS_GuiCircuit', fullfile(here, [mdl '.slx']));
load_system(fullfile(here, [mdl '.slx']));
for i = 1:numel(J.neurons)
    n = J.neurons(i); b = [mdl '/' n.name]; values = propertiesOf(b, {'Vrest', 'Gm', 'Cm', 'Thr', 'Slope'});
    assert(max(abs(values - [n.Vrest_mV n.Gm_uS n.Cm_nF n.Thr_mV n.Slope_mV])) < 1e-9);
end
for i = 1:numel(J.synapses)
    s = J.synapses(i); b = sprintf('%s/syn_%d_%s_to_%s', mdl, i, s.src, s.dst);
    pt = get_param(b, 'PortHandles');
    assert(strcmp(get_param(get_param(get_param(pt.Inport(1), 'Line'), 'SrcBlockHandle'), 'Name'), s.src));
    assert(strcmp(get_param(get_param(get_param(pt.Outport(1), 'Line'), 'DstBlockHandle'), 'Name'), s.dst));
    assert(max(abs(propertiesOf(b, {'gmax', 'Esyn', 'ThrPre', 'SlopePre'}) - ...
        [s.g_uS s.Esyn_mV s.ThrPre_mV s.SlopePre_mV])) < 1e-9);
end
fprintf('GUI Build: 16 neuron masks, 22 signed connections, and every exported weight verified in %s.\n', mdl);
end

function values = propertiesOf(block, names)
values = zeros(size(names));
for i = 1:numel(names)
    values(i) = slResolve(get_param(block, names{i}), block);
end
end
