function setup_reflexes()
% Configure this unpacked copy only. No model is loaded or simulated here.
root=fileparts(mfilename('fullpath'));
source=fullfile(root,'Code','Matlab','SNS_Simscape');
assert(isfile(fullfile(source,'demos','ArmReflexGUI_Interneurons.slx')));
assert(isfile(fullfile(source,'SNS_Library.slx')));
out=fullfile(root,'SNS_GUI','SNS_Simscape_path.txt');
f=fopen(out,'wt'); assert(f>=0,'Cannot write the local path file.');
guard=onCleanup(@()fclose(f));
fprintf(f,'%s\n',source);
fprintf('This copy uses %s\n',source);
end
