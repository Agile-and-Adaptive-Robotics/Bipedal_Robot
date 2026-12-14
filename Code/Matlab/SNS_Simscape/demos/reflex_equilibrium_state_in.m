function state = reflex_equilibrium_state_in(mdl)
% Set the 14 membrane voltages of the interneuron circuit to their resting values through
% Simulink's state API, keeping the GUI-emitted blocks unchanged. Motor activation = 0.12.
volt = reflex_in_voltages();
state = Simulink.BlockDiagram.getInitialState(mdl);
assert(isa(state, 'Simulink.SimulationData.Dataset'), 'Expected a native state dataset');
changed = 0;
for i = 1:state.numElements
    e = state.getElement(i); path = e.BlockPath.getBlock(1); names = strsplit(path, '/');
    if numel(names) == 3 && strcmp(names{3}, 'membraneRC') && isfield(volt, names{2})
        e.Values.Data(:) = volt.(names{2}); state = state.setElement(i, e); changed = changed + 1;
    end
end
assert(changed == 14, 'Expected 14 initialized membranes, found %d', changed);
end
