function folder=run_reflex_demo(whichJoint,mode)
% Run the verified Simulink studies in a fresh output folder.
% run_reflex_demo('knee'), run_reflex_demo('arm') or run_reflex_demo('arm_ii')
% run_reflex_demo('arm_hold') compares 4 loading conditions and 2 empty-cup controls.
% run_reflex_demo('knee','prepare') prepares a new study without simulating.
if nargin<2, mode='run'; end
whichJoint=validatestring(whichJoint,{'knee','arm','arm_ii','arm_hold'});
mode=validatestring(mode,{'run','prepare'});
here=fileparts(mfilename('fullpath'));
root=fullfile(here,'Runs');
if ~isfolder(root), mkdir(root); end
[~,suffix]=fileparts(tempname(root));
folder=fullfile(root,[whichJoint '_' datestr(now,'yyyymmdd_HHMMSS') '_' suffix(end-4:end)]); %#ok<DATST,TNOW1>
assert(~isfolder(folder),'A study already exists at this location.')
mkdir(folder);
original=pwd; oldpath=path;
restore=onCleanup(@()restore_session(original,oldpath)); %#ok<NASGU>
fprintf('Output folder: %s\n',folder);
if strcmp(whichJoint,'knee')
    unzip(fullfile(here,'knee_replay.zip'),folder);
    assert(isfile(fullfile(folder,'study.m')) && isfile(fullfile(folder,'KneeReflexABC.slx')))
    cd(folder);addpath(folder);
    if strcmp(mode,'prepare'),return;end
    models={'KneeReflexABC','SNS_GuiCircuit','SNS_Library'};
    assert(~any(cellfun(@bdIsLoaded,models)),'Open a fresh MATLAB session before running the knee study. This keeps loaded Simulink models intact.')
    study('full');
    assert(numel(dir(fullfile(folder,'full','*.mat')))==14)
else
    library=strtrim(fileread(fullfile(here,'SNS_Simscape_path.txt')));
    demos=fullfile(library,'demos');
    addpath(library,demos);cd(folder);
    if strcmp(whichJoint,'arm_hold')
        analysisFolder=fullfile(here,'Reflex_tests');
        assert(isfile(fullfile(analysisFolder,'elbow_hold.m')) && isfile(fullfile(demos,'ArmReflexGUI_Interneurons.slx')))
        if strcmp(mode,'prepare'),return;end
        addpath(analysisFolder)
        elbow_hold(folder,library);
        assert(numel(dir(fullfile(folder,'*.mat')))==6)
        return
    end
    if strcmp(whichJoint,'arm_ii')
        assert(isfile(fullfile(demos,'run_gui_arm_trials_in.m')) && isfile(fullfile(demos,'ArmReflexGUI_Interneurons.slx')))
        if strcmp(mode,'prepare'),return;end
        assert(~bdIsLoaded('ArmReflexGUI_Interneurons'),'Run the elbow study in a fresh MATLAB session to keep open models intact.')
        run_gui_arm_trials_in(folder);
        assert(numel(dir(fullfile(folder,'arm_gui_*.mat')))==2)
        fprintf('Completed. Results are in %s\n',folder)
        return
    end
    assert(isfile(fullfile(demos,'run_gui_arm_trials.m')) && isfile(fullfile(demos,'ArmReflexGUI.slx')) && isfile(fullfile(demos,'BeerCupReflexDemo.slx')))
    if strcmp(mode,'prepare'),return;end
    assert(~bdIsLoaded('ArmReflexGUI') && ~bdIsLoaded('BeerCupReflexDemo'),'Run the arm study in a fresh MATLAB session to keep open models intact.')
    run_gui_arm_trials(folder);
    assert(numel(dir(fullfile(folder,'arm_*.mat')))==4)
end
fprintf('Completed. Results are in %s\n',folder)
end
function restore_session(original,oldpath)
cd(original);path(oldpath);
end
