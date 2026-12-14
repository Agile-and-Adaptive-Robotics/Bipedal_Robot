function [mdl, J, D] = reflex_dirusso_network(template, mdl, outputFolder, rest_mV, mode)
% Build the reflex circuit with Di Russo's interneurons through the palette's Build callback.
% mode 'match' (default): graded regime; each interneuron is a matched relay of its afferent.
% mode 'pass': switching regime (afferents sit far below or far above the synapse window); each
%   interneuron passes its afferent's state and reaches the upper edge of the window when the
%   afferent does: g = Gm*(Vrest/Vtop - 1), Vtop = ThrPre + SlopePre (solvePass below).
% The saved six-cell circuit (Ia and Ib afferents and two motor neurons) is the starting point.
% The direct Ia inhibition of the antagonist motor neuron is replaced by Ia -> IaIN -> antagonist
% MN. A type II spindle afferent is added with II -> II_E -> own MN and II -> II_I -> antagonist MN
% (Di Russo et al. 2023). Ib keeps its direct connection.
% Each interneuron is a matched relay of its afferent: at the resting point it holds the
% afferent's voltage and passes a small change with unit gain. With V_r = Gm*Vr/(Gm + g*s(V_a)),
% s = (V_a - ThrPre)/SlopePre, the two conditions give
%   g  = Gm*SlopePre/(ThrPre - 2*Va)
%   Vr  = Va*(Gm + g*s*)/Gm
% rest_mV.('SN_Ia_<side>') is the resting voltage of each Ia afferent. The new type II afferent
% receives the same resting current, so it is given the same voltage.
here = fileparts(mfilename('fullpath')); addpath(here, fileparts(here), fullfile(fileparts(here), 'gui'));
if ~isfolder(outputFolder), mkdir(outputFolder); end
load_system(fullfile(here, [template '.slx']));
blocks = find_system(template, 'SearchDepth', 1, 'Type', 'Block');
neurons = struct('name', {}, 'Vrest_mV', {}, 'Gm_uS', {}, 'Cm_nF', {}, 'Thr_mV', {}, 'Slope_mV', {});
synapses = struct('src', {}, 'dst', {}, 'g_uS', {}, 'Esyn_mV', {}, 'ThrPre_mV', {}, 'SlopePre_mV', {});
for i = 1:numel(blocks)
    b = blocks{i}; ref = get_param(b, 'ReferenceBlock');
    if strcmp(ref, 'SNS_Library/NonSpikingNeuron')
        values = propertiesOf(b, {'Vrest', 'Gm', 'Cm', 'Thr', 'Slope'});
        neurons(end+1) = struct('name', get_param(b, 'Name'), 'Vrest_mV', values(1), ...
            'Gm_uS', values(2), 'Cm_nF', values(3), 'Thr_mV', values(4), 'Slope_mV', values(5)); %#ok<AGROW>
    elseif strcmp(ref, 'SNS_Library/NonSpikingSynapse')
        ports = get_param(b, 'PortHandles');
        src = get_param(get_param(ports.Inport(1), 'Line'), 'SrcBlockHandle');
        dst = get_param(get_param(ports.Outport(1), 'Line'), 'DstBlockHandle');
        assert(isscalar(dst));
        values = propertiesOf(b, {'gmax', 'Esyn', 'ThrPre', 'SlopePre'});
        synapses(end+1) = struct('src', get_param(src, 'Name'), 'dst', get_param(dst, 'Name'), ...
            'g_uS', values(1), 'Esyn_mV', values(2), 'ThrPre_mV', values(3), 'SlopePre_mV', values(4)); %#ok<AGROW>
    end
end
assert(numel(neurons) == 6 && numel(synapses) == 6, 'Unexpected source topology');
sides = arrayfun(@(n) erase(n.name, 'SN_Ia_'), neurons(startsWith({neurons.name}, 'SN_Ia_')), 'UniformOutput', false);
assert(numel(sides) == 2, 'Expected two Ia afferents');
sides = sides(:)';

% Relay interneurons and their afferent synapses.
D = struct('side', {}, 'relay', {}, 'afferent', {}, 'Va_mV', {}, 'g_uS', {}, 'Vr_mV', {}, 'dev0_mV', {}, 'dev1_mV', {}, 'dev5_mV', {});
newNeurons = neurons; newSynapses = synapses;
[ownMN, ~] = motorNeurons(synapses, sides{1});
iaSyn = find(strcmp({synapses.src}, ['SN_Ia_' sides{1}]) & strcmp({synapses.dst}, ownMN), 1);
window = [synapses(iaSyn).ThrPre_mV, synapses(iaSyn).SlopePre_mV];
for s = 1:2
    a = 3 - s; side = sides{s};
    aff = ['SN_Ia_' side]; k = find(strcmp({neurons.name}, aff), 1);
    if nargin < 5 || isempty(mode), mode = 'match'; end
    if strcmp(mode, 'match'), Va = rest_mV.(aff); else, Va = window(1) + window(2); end
    for T = {'Ia', 'II'}
        for R = relayNames(T{1})
            R = R{1};
            if strcmp(mode, 'match')
                [g, Vr] = solveRelay(neurons(k).Gm_uS, Va, window(1), window(2));
            else
                [g, Vr] = solvePass(neurons(k).Gm_uS, neurons(k).Vrest_mV, Va);
            end
            newNeurons(end+1) = struct('name', [R '_' side], 'Vrest_mV', Vr, 'Gm_uS', neurons(k).Gm_uS, ...
                'Cm_nF', neurons(k).Cm_nF, 'Thr_mV', neurons(k).Thr_mV, 'Slope_mV', neurons(k).Slope_mV); %#ok<AGROW>
            newSynapses(end+1) = struct('src', ['SN_' T{1} '_' side], 'dst', [R '_' side], 'g_uS', g, ...
                'Esyn_mV', 0, 'ThrPre_mV', window(1), 'SlopePre_mV', window(2)); %#ok<AGROW>
            v = Va + [0 -1 5];
            vr = neurons(k).Gm_uS * Vr ./ (neurons(k).Gm_uS + g * max(0, min(1, (v - window(1)) / window(2))));
            dev = vr - v;
            D(end+1) = struct('side', side, 'relay', R, 'afferent', T{1}, 'Va_mV', Va, 'g_uS', g, 'Vr_mV', Vr, ...
                'dev0_mV', dev(1), 'dev1_mV', dev(2), 'dev5_mV', dev(3)); %#ok<AGROW>
        end
    end
    % The old direct Ia -> antagonist MN synapse: its strength moves to IaIN -> antagonist MN.
    [~, antagMN] = motorNeurons(synapses, side);
    kOld = find(strcmp({synapses.src}, aff) & strcmp({synapses.dst}, antagMN), 1);
    assert(isscalar(kOld), 'Expected one Ia synapse to the antagonist motor neuron on side %s', side);
    newSynapses(kOld).src = ['IaIN_' side];
    % Type II strengths equal the Ia strengths onto the same motor neuron (no source value exists).
    newSynapses(end+1) = synapses(iaSynSide(synapses, sides, s));
    newSynapses(end).src = ['II_E_' side];
    newSynapses(end+1) = synapses(kOld);
    newSynapses(end).src = ['II_I_' side];
    % Add the type II afferent: same cell as the Ia afferent.
    newNeurons(end+1) = neurons(k); newNeurons(end).name = ['SN_II_' side];
end
assert(numel(newNeurons) == 14 && numel(newSynapses) == 16, 'Unexpected repaired topology');
J = struct('neurons', newNeurons, 'synapses', newSynapses);
source = fullfile(outputFolder, 'reflex_source_interneurons.json');
fid = fopen(source, 'w'); fwrite(fid, jsonencode(J, 'PrettyPrint', true)); fclose(fid);
app = SNSGui(); app.f.Visible = 'off'; closing = onCleanup(@() delete(app.f)); %#ok<NASGU>
app.loadJson(source); app.cbBuild([], [], outputFolder);
emitted = jsondecode(fileread(fullfile(outputFolder, 'circuit_last.json')));
for i = 1:numel(J.neurons)
    assert(isequal(J.neurons(i), emitted.neurons(i)), 'GUI changed a neuron property');
end
for i = 1:numel(J.synapses)
    assert(isequal(J.synapses(i), emitted.synapses(i)), 'GUI changed a synapse property');
end
load_system(fullfile(outputFolder, 'SNS_GuiCircuit.slx'));
if bdIsLoaded(mdl), close_system(mdl, 0); end
save_system('SNS_GuiCircuit', fullfile(here, [mdl '.slx']));
load_system(fullfile(here, [mdl '.slx']));
for i = 1:numel(J.neurons)
    n = J.neurons(i); b = [mdl '/' n.name]; values = propertiesOf(b, {'Vrest', 'Gm', 'Cm', 'Thr', 'Slope'});
    assert(max(abs(values - [n.Vrest_mV n.Gm_uS n.Cm_nF n.Thr_mV n.Slope_mV])) < 1e-10);
end
for i = 1:numel(J.synapses)
    s = J.synapses(i); b = sprintf('%s/syn_%d_%s_to_%s', mdl, i, s.src, s.dst);
    pt = get_param(b, 'PortHandles');
    assert(strcmp(get_param(get_param(get_param(pt.Inport(1), 'Line'), 'SrcBlockHandle'), 'Name'), s.src));
    assert(strcmp(get_param(get_param(get_param(pt.Outport(1), 'Line'), 'DstBlockHandle'), 'Name'), s.dst));
    assert(max(abs(propertiesOf(b, {'gmax', 'Esyn', 'ThrPre', 'SlopePre'}) - ...
        [s.g_uS s.Esyn_mV s.ThrPre_mV s.SlopePre_mV])) < 1e-10);
end
fprintf('GUI Build: 14 neuron masks, 16 signed connections, and every exported weight verified in %s.\n', mdl);
if strcmp(mode, 'match')
    for i = 1:numel(D)
        fprintf('Relay %s (type %s afferent, side %s): afferent at %.4f mV, g %.6f uS, relay resting %.4f mV; relay minus afferent %+.2e mV at rest, %+.4f mV at -1 mV, %+.4f mV at +5 mV.\n', ...
            D(i).relay, D(i).afferent, D(i).side, D(i).Va_mV, D(i).g_uS, D(i).Vr_mV, D(i).dev0_mV, D(i).dev1_mV, D(i).dev5_mV);
    end
else
    fprintf('Relays in pass mode: resting %.4f mV, g %.6f uS; each relay reaches %.4f mV (upper edge of the window) when its afferent does and sits at rest while the afferent is below %.4f mV.\n', ...
        D(1).Vr_mV, D(1).g_uS, D(1).Va_mV, window(1));
end
end

function names = relayNames(T)
if strcmp(T, 'Ia'), names = {'IaIN'}; else, names = {'II_E', 'II_I'}; end
end

function [g, Vr] = solveRelay(Gm, Va, thr, slope)
% V_r(Va) = Va and dV_r/dVa = 1 at the resting voltage Va.
s = (Va - thr) / slope;                 % active fraction of the relay synapse at rest
g = Gm * slope / (thr - 2 * Va);        % from -Va*g = slope*(Gm + g*s)
Vr = round(Va * (Gm + g * s) / Gm, 4);  % the GUI stores neuron parameters with four decimals
end

function [g, Vr] = solvePass(Gm, Vrest, Vtop)
% Switching regime: the relay output is Vr*Gm/(Gm + g*s) and must equal Vtop when s = 1.
g = Gm * (Vrest / Vtop - 1);
Vr = Vrest;
end

function k = iaSynSide(synapses, sides, s)
[ownMN, ~] = motorNeurons(synapses, sides{s});
k = find(strcmp({synapses.src}, ['SN_Ia_' sides{s}]) & strcmp({synapses.dst}, ownMN), 1);
assert(isscalar(k), 'Expected the Ia synapse onto the own motor neuron');
end

function [own, antag] = motorNeurons(synapses, side)
% The motor neuron that a Ia afferent excites and the one that it inhibits.
src = strcmp({synapses.src}, ['SN_Ia_' side]); dst = {synapses(src).dst}; E = [synapses(src).Esyn_mV];
own = dst{E == 0}; antag = dst{E < 0};
assert(sum(E == 0) == 1 && sum(E < 0) == 1, 'Expected one excitatory and one inhibitory Ia synapse on side %s', side);
end

function values = propertiesOf(block, names)
values = zeros(size(names));
for i = 1:numel(names)
    values(i) = slResolve(get_param(block, names{i}), block);
end
end
