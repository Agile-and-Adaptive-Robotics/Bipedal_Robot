function build_knee(outputFolder)
% Di Russo et al. (2023) Fig. 4(a-c) pathways on the existing SNSGui knee.
here=fileparts(mfilename('fullpath'));addpath(here);
if ~isfolder(outputFolder), mkdir(outputFolder); end
mdl='KneeReflexABC'; build_reflex(mdl,here,outputFolder);
load_system('SNS_Library');
j = jsondecode(fileread(fullfile(here, 'gait2392_reflex_geometry.json')));
muscleNames = {'vas_med_r','vas_lat_r','vas_int_r','bifemsh_r'}; sides = {'VM','VL','VI','flex'};
a0 = .12; q0 = pi / 4; eq = j.opensim_equilibria;
ma = zeros(1, 4); force0 = zeros(1, 4); fiber0 = zeros(1, 4); pars = cell(1, 4);
for i = 1:4
    x = j.muscles.(muscleNames{i}); ma(i) = x.length_gradient_m_per_rad(46);
    k = find([eq.angle] == 45 & [eq.activation] == a0 & strcmp({eq.muscle}, muscleNames{i}), 1);
    force0(i) = eq(k).force_N; fiber0(i) = eq(k).fiber_length_m;
    pars{i} = [x.Fmax x.l_opt x.l_slack deg2rad(x.alpha_deg) x.v_max x.FmaxTendonStrain ...
        x.FmaxMuscleStrain x.KshapePassive x.KshapeActive x.Af x.Flen x.fv_linear_extrap_threshold x.minimum_activation];
end
balancedLoad = sum(force0 .* ma); % external flexion moment balancing tonic co-contraction
% At 45 degrees both Ia cells and both type II cells receive 3 nA. Ib is proportional to each
% equilibrium force. Set the four tonic inputs for equal starting activation.
volt = reflex_in_voltages(); v0 = volt.MN_VM;
desc = zeros(1, 4);
for i = 1:4
    desc(i) = tonicCurrent(mdl, ['MN_' sides{i}], volt, v0);
end
params = struct('activationTime', j.muscles.vas_med_r.activation_time_constant, ...
    'deactivationTime', j.muscles.vas_med_r.deactivation_time_constant, ...
    'sensoryPulse', 2, 'iiPulse', 0, 'ibPulse', 0, 'flexPulse', 0, 'iiGain', 1, 'tapTorque', 0, 'eventTime', 20, 'pulseDuration', .03, 'torqueDuration', .025);
fn = fieldnames(params); preload = '';
for i = 1:numel(fn), preload = [preload sprintf('%s=%.16g;\n', fn{i}, params.(fn{i}))]; end %#ok<AGROW>
set_param(mdl, 'SolverType', 'Variable-step', 'Solver', 'ode15s', 'MaxStep', '0.001', 'RelTol', '1e-7', 'AbsTol', '1e-9', ...
    'StopTime', '35', 'PreLoadFcn', preload, 'SignalLogging', 'off', 'UnconnectedInputMsg', 'none', ...
    'UnconnectedOutputMsg', 'none', 'Description', 'GUI-built circuit with Ia, Ib, and type II interneurons, four compliant Gait2392 musculotendon blocks, and a one-degree-of-freedom knee.');
evalin('base', preload);
B = @(name, lib, pos, varargin) add_block(lib, [mdl '/' name], 'Position', pos, varargin{:});
W = @(a, b) add_line(mdl, a, b, 'autorouting', 'on');
% Positive flexion: I*qdd = external torque - sum(F*dL/dq) - b*qd - K*(q-q0).
B('Moment', 'simulink/Math Operations/Sum', [523 729 548 791], 'Inputs', '++------');
B('Inertia', 'simulink/Math Operations/Gain', [599 724 657 758], 'Gain', '1/0.12');
B('Speed', 'simulink/Continuous/Integrator', [685 723 722 757]);
B('Angle', 'simulink/Continuous/Integrator', [754 723 797 757], 'InitialCondition', num2str(q0, 17));
B('Damping', 'simulink/Math Operations/Gain', [740 795 800 825], 'Gain', '0.6');
B('RestAngle', 'simulink/Math Operations/Bias', [803 800 853 830], 'Bias', num2str(-q0, 17));
B('ReturnSpring', 'simulink/Math Operations/Gain', [871 800 924 830], 'Gain', '0.5');
B('Counterweight', 'simulink/Sources/Constant', [420 722 465 751], 'Value', num2str(balancedLoad, 17));
W('Moment/1', 'Inertia/1'); W('Inertia/1', 'Speed/1'); W('Speed/1', 'Angle/1');
W('Speed/1', 'Damping/1'); W('Angle/1', 'RestAngle/1'); W('RestAngle/1', 'ReturnSpring/1');
W('Counterweight/1', 'Moment/1'); W('Damping/1', 'Moment/7'); W('ReturnSpring/1', 'Moment/8');
addPulse(mdl, 'IaPulse', 'sensoryPulse', 'pulseDuration', [10 70]);
addPulse(mdl, 'TypeIIPulse', 'iiPulse', 'pulseDuration', [10 930]);
addPulse(mdl, 'IbPulse', 'ibPulse', 'pulseDuration', [10 1050]);
addPulse(mdl, 'FlexPulse', 'flexPulse', 'pulseDuration', [10 1170]);
addPulse(mdl, 'FlexionTorque', 'tapTorque', 'torqueDuration', [150 650]);
W('FlexionTorque/1', 'Moment/2');
records = {'Angle', 'th'; 'Speed', 'thd'; 'IaPulse', 'stim'; 'FlexionTorque', 'tap'; 'TypeIIPulse', 'stimII'; 'IbPulse','stimIb'; 'FlexPulse','stimFlex'};
for i = 1:4
    s = sides{i}; x = j.muscles.(muscleNames{i}); y = 90 + 260 * (i - 1);
    n = @(base) [base '_' s]; out = @(block) [block '/1'];
    l = n('PathLength'); r = n('PathGradient'); bio = muscleNames{i};
    grid = mat2str(deg2rad(j.flexion_deg.'), 17);
    B(l, 'simulink/Lookup Tables/1-D Lookup Table', [1680 y + 125 1770 y + 157], ...
      'BreakpointsForDimension1', grid, 'Table', mat2str(x.length_m.', 17), 'InterpMethod', 'Linear point-slope', 'ExtrapMethod', 'Clip');
    B(r, 'simulink/Lookup Tables/1-D Lookup Table', [1680 y + 165 1770 y + 197], ...
      'BreakpointsForDimension1', grid, 'Table', mat2str(x.length_gradient_m_per_rad.', 17), 'InterpMethod', 'Linear point-slope', 'ExtrapMethod', 'Clip');
    W('Angle/1', [l '/1']); W('Angle/1', [r '/1']);
    a = n('Activation'); add_knee_activation(mdl, a, num2str(a0, 17), [1515 y 1605 y + 59]);
    set_param([mdl '/' a '/Activation'], 'LowerSaturationLimit', num2str(x.minimum_activation, 17));
    W([n('MN') '/2'], [a '/1']);
    addMuscle(mdl, bio, pars{i}, fiber0(i), [1820 y 1935 y + 80], here);
    W(out(a), [bio '/1']); W(out(l), [bio '/2']);
    moment = n('MuscleMoment'); B(moment, 'simulink/Math Operations/Product', [1990 y + 50 2025 y + 84]);
    W([bio '/1'], [moment '/1']); W(out(r), [moment '/2']); W(out(moment), sprintf('Moment/%d', 2 + i));
    % Physical spindle input from normalized fiber stretch and fiber velocity.
    len = n('FiberExcursion'); vel = n('FiberVelocity'); base = n('SpindleRest');
    B(len, 'simulink/Math Operations/Gain', [80 y + 75 136 y + 105], 'Gain', num2str(1 / x.l_opt, 17));
    B(base, 'simulink/Math Operations/Bias', [157 y + 75 212 y + 105], 'Bias', num2str(.5 - fiber0(i) / x.l_opt, 17));
    B(vel, 'simulink/Math Operations/Gain', [155 y + 116 217 y + 145], 'Gain', num2str(1 / x.l_opt, 17));
    iaBlock = n('Spindle'); ibBlock = n('TendonOrgan'); iiBlock = n('TypeIISpindle');
    B(iaBlock, 'SNS_Library/IaMuscleSpindle', [260 y + 25 330 y + 90], 'Wl', '6', 'Wv', '3', 'Imax', '10');
    B(ibBlock, 'SNS_Library/IbGolgiTendon', [260 y + 101 330 y + 163], 'Kf', num2str(.02 + .0022 * (i == 4), 17), 'Imax', '10');
    add_type_ii_spindle([mdl '/' iiBlock], '6', '10', [260 y + 176 330 y + 238]);
    W([bio '/2'], [len '/1']); W(out(len), [base '/1']); W([bio '/3'], [vel '/1']);
    W(out(base), [iaBlock '/1']); W(out(vel), [iaBlock '/2']); W([bio '/1'], [ibBlock '/1']);
    W(out(base), [iiBlock '/1']);
    c = n('Tonic'); B(c, 'simulink/Sources/Constant', [1125 y - 16 1202 y + 11], 'Value', num2str(desc(i), 17));
    W(out(c), [n('MN') '/1']);
    records = [records; {n('MN'), n('V_MN'); a, n('A'); bio, n('F'); iaBlock, n('Ia'); ibBlock, n('Ib'); iiBlock, n('II'); ...
        l, n('Lmt'); [bio '/2'], n('Lfiber'); [bio '/3'], n('Vfiber'); moment, n('T')}]; %#ok<AGROW>
end
% Preserve a single current scale per sensory modality. Each muscle has
% independent dynamics and receptor blocks. Average after saturation.
sources={'Spindle','TypeIISpindle','TendonOrgan'};
modes={'Ia','II','Ib'};
pulses={'IaPulse','TypeIIPulse','IbPulse'};
for jn=1:3
    kind=modes{jn}; block=sources{jn}; y=1280+130*jn;
    agg=['Sum_' kind]; meanBlock=['Mean_' kind];
    B(agg,'simulink/Math Operations/Sum',[390 y 422 y+60],'Inputs','+++');
    B(meanBlock,'simulink/Math Operations/Gain',[450 y 500 y+35],'Gain','1/3');
    for i=1:3, W([block '_' sides{i} '/1'],sprintf('%s/%d',agg,i)); end
    W(out(agg),[meanBlock '/1']);
    records=[records;{meanBlock,[kind '_ext']}]; %#ok<AGROW>
    for p=1:2
        if p==1, side='ext'; src=meanBlock; else, side='flex'; src=[block '_flex']; end
        yy=y+52*(p-1);
        if jn==2
            minus=['II_delta_' side]; gain=['II_gain_' side]; plus=['II_base_' side];
            B(minus,'simulink/Math Operations/Bias',[540 yy 580 yy+30],'Bias','-3');
            B(gain,'simulink/Math Operations/Gain',[600 yy 645 yy+30],'Gain','iiGain');
            B(plus,'simulink/Math Operations/Bias',[665 yy 700 yy+30],'Bias','3');
            W(out(src),[minus '/1']);W(out(minus),[gain '/1']);W(out(gain),[plus '/1']);src=plus;
        end
        if p==1 || jn==1
            inj=['Inject_' kind '_' side]; pulse=pulses{jn};
            if p==2,pulse='FlexPulse';end
            B(inj,'simulink/Math Operations/Sum',[735 yy 775 yy+32],'Inputs','++');
            W(out(src),[inj '/1']);W(out(pulse),[inj '/2']);src=inj;
        end
        W(out(src),['SN_' kind '_' side '/1']);
    end
end
for side={'ext','flex'}
    for n={'SN_Ia','SN_Ib','SN_II','IbIN','IaIN','II_E','II_I'}
        name=[n{1} '_' side{1}];records=[records;{name,['V_' name]}]; %#ok<AGROW>
    end
end
for i = 1:size(records, 1)
    b = records{i, 1}; if ~contains(b, '/'), b = [b '/1']; end
    dest = ['log_' records{i, 2}]; y = 48 * i;
    B(dest, 'simulink/Sinks/To Workspace', [2160 y 2240 y + 25], 'VariableName', dest, 'SaveFormat', 'Timeseries');
    W(b, [dest '/1']);
end
save_system(mdl, fullfile(here, [mdl '.slx'])); close_system(mdl, 0); 
fprintf('Created %s with elastic Gait2392 antagonists, %.8f Nm static counter-torque, tonic input per vastus %.6f and flexor %.6f nA.\n', ...
    mdl, balancedLoad, desc(1), desc(4));
end

function desc = tonicCurrent(mdl, mn, volt, v0)
% Constant current that holds motor neuron mn at v0 when every presynaptic cell sits at its resting voltage.
ref = get_param([mdl '/' mn], 'ReferenceBlock'); assert(strcmp(ref, 'SNS_Library/NonSpikingNeuron'));
Gm = slResolve(get_param([mdl '/' mn], 'Gm'), [mdl '/' mn]); Vrest = slResolve(get_param([mdl '/' mn], 'Vrest'), [mdl '/' mn]);
syn = find_system(mdl, 'SearchDepth', 1, 'Regexp', 'on', 'Name', ['^syn_\d+_\w+_to_' mn '$']);
assert(~isempty(syn), 'No synapses onto %s', mn);
curr = 0;
for k = 1:numel(syn)
    pt = get_param(syn{k}, 'PortHandles');
    src = get_param(get_param(get_param(pt.Inport(1), 'Line'), 'SrcBlockHandle'), 'Name');
    g = slResolve(get_param(syn{k}, 'gmax'), syn{k}); E = slResolve(get_param(syn{k}, 'Esyn'), syn{k});
    thr = slResolve(get_param(syn{k}, 'ThrPre'), syn{k}); slope = slResolve(get_param(syn{k}, 'SlopePre'), syn{k});
    s = max(0, min(1, (volt.(src) - thr) / slope));
    curr = curr + g * s * (E - v0);
end
desc = Gm * (v0 - Vrest) - curr;
end

function addPulse(mdl, name, amplitude, duration, xy)
x = xy(1); y = xy(2); on = [name 'On']; off = [name 'Off'];
add_block('simulink/Sources/Step', [mdl '/' on], 'Position', [x y x + 27 y + 20], 'Time', 'eventTime', 'After', amplitude);
add_block('simulink/Sources/Step', [mdl '/' off], 'Position', [x y + 30 x + 27 y + 50], 'Time', ['eventTime+' duration], 'After', ['-' amplitude]);
add_block('simulink/Math Operations/Sum', [mdl '/' name], 'Position', [x + 62 y + 8 x + 87 y + 40], 'Inputs', '++');
add_line(mdl, [on '/1'], [name '/1'], 'autorouting', 'on'); add_line(mdl, [off '/1'], [name '/2'], 'autorouting', 'on');
end

function addMuscle(mdl, name, params, initial, position, here)
b = [mdl '/' name]; add_block('built-in/Subsystem', b, 'Position', position);
B = @(n, src, pos, varargin) add_block(src, [b '/' n], 'Position', pos, varargin{:});
W = @(src, dst) add_line(b, src, dst, 'autorouting', 'on');
B('Activation', 'simulink/Sources/In1', [25 35 55 50], 'Port', '1');
B('PathLength', 'simulink/Sources/In1', [25 70 55 85], 'Port', '2');
B('MuscleParameters', 'simulink/Sources/Constant', [50 165 148 193], 'Value', mat2str(params, 17));
B('FiberLength', 'simulink/Continuous/Integrator', [352 134 400 171], 'InitialCondition', num2str(initial, 17), ...
  'LimitOutput', 'on', 'LowerSaturationLimit', num2str(max(.01 * params(2), params(2) * sin(params(4)) / sin(acos(.1))), 17), 'UpperSaturationLimit', 'inf');
B('Thelen', 'simulink/User-Defined Functions/MATLAB Function', [177 34 288 125]);
chart = find(sfroot, '-isa', 'Stateflow.EMChart', 'Path', [b '/Thelen']);
chart.Script = fileread(fullfile(here, 'thelen_reflex_fiber.m'));
B('Force', 'simulink/Sinks/Out1', [467 40 502 53], 'Port', '1');
B('Fiber', 'simulink/Sinks/Out1', [467 150 502 165], 'Port', '2');
B('FiberSpeed', 'simulink/Sinks/Out1', [467 101 502 115], 'Port', '3');
W('Activation/1', 'Thelen/1'); W('PathLength/1', 'Thelen/2'); W('FiberLength/1', 'Thelen/3'); W('MuscleParameters/1', 'Thelen/4');
W('Thelen/1', 'Force/1'); W('Thelen/2', 'FiberLength/1'); W('FiberLength/1', 'Fiber/1'); W('Thelen/2', 'FiberSpeed/1');
mask = Simulink.Mask.create(b); mask.Type = 'Gait2392 Thelen2003 biological muscle'; mask.Display = sns_icon_muscle('BIO');
mask.Description = 'Elastic tendon, active and passive fibers, and constant-height pennation driven by Gait2392 parameters.';
end
