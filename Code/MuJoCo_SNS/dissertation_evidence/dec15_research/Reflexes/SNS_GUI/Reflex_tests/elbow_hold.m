function elbow_hold(output,library)
% Run from a fresh MATLAB session. The saved SLX is loaded and closed unsaved.
% The source angle is positive downward. The plotting code reverses its sign.
here=fileparts(mfilename('fullpath'));
if nargin<1, output=tempname; end
if nargin<2
    library=strtrim(fileread(fullfile(here,'..','SNS_Simscape_path.txt')));
end
if ~isfolder(output),mkdir(output);end
[ok,meta]=fileattrib(output);assert(ok);output=meta.Name;
original=pwd; paths=path;
restore=onCleanup(@()restorePath(original,paths)); %#ok<NASGU>
cd(output);demos=fullfile(library,'demos');addpath(library,demos);
mdl='ArmReflexGUI_Interneurons';
assert(~bdIsLoaded(mdl),'Open a fresh MATLAB session first.')
load_system(fullfile(demos,[mdl '.slx']));
finish=onCleanup(@()close_system(mdl,0)); %#ok<NASGU>
syn=find_system(mdl,'SearchDepth',1,'Regexp','on','Name','^syn_');assert(numel(syn)==16)
% The original ramp has no stopping time. Cap its output on both branches.
joint=[mdl '/ElbowModel'];
assert(strcmp(get_param([joint '/mCupR'],'Slope'),'pourRate'));
delete_line(joint,'mCupR/1','LcupM/1');delete_line(joint,'mCupR/1','O_mCup/1');
add_block('simulink/Discontinuities/Saturation',[joint '/EndOfPour'],'UpperLimit','0.625','LowerLimit','0','Position',[141 232 175 267]);
add_line(joint,'mCupR/1','EndOfPour/1','autorouting','on');
add_line(joint,'EndOfPour/1','LcupM/1','autorouting','on');
add_line(joint,'EndOfPour/1','O_mCup/1','autorouting','on');
% Set only the two motor-neuron voltages to their tonic steady states.
% Use the actual tonic drives and Gm. The existing actuator states already
% hold the unloaded forearm level. All other initial states are preserved.
state=Simulink.BlockDiagram.getInitialState(mdl);
v0=struct('MN_biceps',-52+evalin('base','desc_bi')/.5,'MN_triceps',-52+evalin('base','desc_tri')/.5);
assert(abs(v0.MN_biceps+45-evalin('base','A_bi0'))<1.e-7 && abs(v0.MN_triceps+45-evalin('base','A_tri0'))<1.e-7)
changed=0;
for j=1:state.numElements
    e=state.getElement(j);parts=strsplit(e.BlockPath.getBlock(1),'/');
    if numel(parts)==3 && strcmp(parts{3},'membraneRC') && isfield(v0,parts{2})
        assert(abs(e.Values.Data(1)+52)<1e-7);
        e.Values.Data(:)=v0.(parts{2});state=state.setElement(j,e);changed=changed+1;
    end
end
assert(changed==2);assert(strcmp(get_param(mdl,'Solver'),'ode45'));
fprintf('MATLAB %s, ode45. MN voltages %.9f, %.9f mV\n',version,v0.MN_biceps,v0.MN_triceps)
signals={'th','mCup','F_bi','F_tri','A_bi','A_tri','V_MN_bi','V_MN_tri','P_bi'};
for item={'empty_original','empty_balanced','intact','without_Ib','without_II','off'}
    tag=item{1};target=fullfile(output,[tag '.mat']);
    if isfile(target),fprintf('Already saved %s\n',target);continue;end
    empty=startsWith(tag,'empty'); balanced=~strcmp(tag,'empty_original');
    if empty,rate=0;duration=2;else,rate=.0625;duration=15;end
    time=(0:.001:duration).';
    in=Simulink.SimulationInput(mdl);
    if balanced,in=in.setInitialState(state);end
    in=in.setVariable('pourRate',rate);
    in=in.setModelParameter('ReturnWorkspaceOutputs','on','StopTime',num2str(duration), ...
        'MaxStep','0.001','RelTol','1e-6','AbsTol','1e-9');
    if empty || strcmp(tag,'off'),removed=syn;
    elseif strcmp(tag,'without_Ib'),removed=syn(contains(syn,'_SN_Ib_'));assert(numel(removed)==2)
    elseif strcmp(tag,'without_II'),removed=syn(contains(syn,'_SN_II_'));assert(numel(removed)==4)
    else,removed={};end
    for k=1:numel(removed),in=in.setBlockParameter(removed{k},'gmax','0');end
    tic;res=sim(in);wallSeconds=toc;
    samples=zeros(numel(time),numel(signals));
    for k=1:numel(signals)
        ts=res.get(['log_' signals{k}]);[knots,idx]=unique(ts.Time,'last');
        assert(knots(end)>=time(end)-1e-9 && all(isfinite(ts.Data(:))))
        samples(:,k)=interp1(knots,ts.Data(idx),time);
    end
    assert(all(isfinite(samples(:))) && max(abs(samples(:,2)-min(rate*time,.625)))<2e-7)
    if balanced,assert(abs(samples(1,7)-v0.MN_biceps)<1e-7 && abs(samples(1,8)-v0.MN_triceps)<1e-7);end
    if ~empty,assert(range(samples(:,1))>.001 && max(abs(samples(time>=10.001,2)-.625))<1.e-9);end
    save(target,'samples','signals','time','tag','v0','rate','balanced','removed','wallSeconds','-v7');
    angle=-rad2deg(samples(:,1));tail=time>=duration-1;
    msg=sprintf('%s, %d samples, %.3f s wall, angle [%.8f, %.8f] deg, last second mean %.8f deg, range %.8f deg.',tag,numel(time),wallSeconds,min(angle),max(angle),mean(angle(tail)),range(angle(tail)));
    disp(msg);fp=fopen(fullfile(output,'CHECKPOINT.md'),'a');fprintf(fp,'- %s\n',msg);fclose(fp);
end
fprintf('Results in %s\n',output)
end
function restorePath(original,paths)
cd(original);path(paths)
end
