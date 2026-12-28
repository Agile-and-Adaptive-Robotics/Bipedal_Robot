function study(mode)
% Run the GUI-built 18-neuron Ia, II, Ib experiment in an isolated folder.
if nargin<1, mode='full';end
root=fileparts(mfilename('fullpath')); addpath(root); cd(root);
disp(version);
outdir = fullfile(root,mode);
if ~isfolder(outdir),mkdir(outdir);end
if strcmp(mode,'full')
    build_knee(fullfile(root,'gui'));
end
mdl='KneeReflexABC';load_system(fullfile(root,[mdl '.slx']));
cleanup=onCleanup(@()close_system(mdl,0));
syn=find_system(mdl,'SearchDepth',1,'Regexp','on','Name','^syn_');
assert(numel(syn)==32);
state=reflex_equilibrium_state_in(mdl);
logs=find_system(mdl,'SearchDepth',1,'BlockType','ToWorkspace');names=get_param(logs,'VariableName');
signals=cellfun(@(n)n(5:end),names,'UniformOutput',false);
labels={'control','ia','ii','ib','torque','noII_control','noII_torque','flex','half_ia','off_control','off_ia','off_torque','fine_control','fine_ia'};
if strcmp(mode,'repeat'),labels={'control','ia','torque'};end
if strcmp(mode,'quarter'),labels={'control','ia'};end
for k=1:numel(labels)
    tag=labels{k};file=fullfile(outdir,[tag '.mat']);
    if isfile(file),fprintf('Skipping saved trial %s\n',tag);continue;end
    off=startsWith(tag,'off_'); onset=20; finalTime=35; maxStep=.001;
    if startsWith(tag,'fine'),maxStep=.0005;end
    if strcmp(mode,'quarter'),maxStep=.00025;end
    current=2*endsWith(tag,'ia');if startsWith(tag,'half'),current=current/2;end
    in=Simulink.SimulationInput(mdl);in=in.setInitialState(state);
    in=in.setVariable('sensoryPulse',current).setVariable('tapTorque',double(endsWith(tag,'torque'))).setVariable('eventTime',onset);
    in=in.setVariable('iiPulse',2*strcmp(tag,'ii')).setVariable('ibPulse',2*strcmp(tag,'ib')).setVariable('flexPulse',2*strcmp(tag,'flex'));
    in=in.setVariable('iiGain',double(~startsWith(tag,'noII_')));
    if off
        for i=1:numel(syn),in=in.setBlockParameter(syn{i},'gmax','0');end
        for s={'VM','VL','VI','flex'},in=in.setBlockParameter([mdl '/Tonic_' s{1}],'Value','4.1');end
    end
    in=in.setModelParameter('StopTime',num2str(finalTime),'MaxStep',num2str(maxStep),'ReturnWorkspaceOutputs','on');
    tic;out=sim(in);wallSeconds=toc;time=(0:.0005:finalTime).'; samples=zeros(numel(time),numel(signals));
    for i=1:numel(names)
        ts=out.get(names{i});[knots,ix]=unique(ts.Time,'last');values=double(ts.Data(ix));
        assert(knots(end)>=finalTime-1e-9 && all(isfinite(values)));
        how='linear';if startsWith(signals{i},'stim')||strcmp(signals{i},'tap'),how='previous';end
        samples(:,i)=interp1(knots, values,time,how);assert(all(isfinite(samples(:,i))));
    end
    save(file,'time','samples','signals','onset','tag','off','maxStep','wallSeconds','current','-v7');
    angles=rad2deg(samples(:,strcmp(signals,'th')));q0=angles(time==onset);
    msg=sprintf('%s, %.9g s wall time, %.9f degrees before, %.9f to %.9f degrees after',tag,wallSeconds,q0,min(angles(time>=onset)),max(angles(time>=onset)));
    disp(msg);
    fp=fopen(fullfile(root,'CHECKPOINT.md'),'a');fprintf(fp,'- %s / %s\n',mode,msg);fclose(fp);
    assert(abs(q0-45)<.01 && max(abs(angles-45))<15,'Unexpected drift or large motion');
end
end
