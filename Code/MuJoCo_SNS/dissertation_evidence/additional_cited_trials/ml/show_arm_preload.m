function show_arm_preload
% Print the tonic-current definitions in the saved arm model's preload.
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/SNS_Simscape/demos/ArmReflexGUI.slx';
load_system(p);
s = regexprep(get_param('ArmReflexGUI', 'PreLoadFcn'), '\s+', ' ');
tok = regexp(s, '(desc_\w+ *= *[^;]+;)', 'tokens');
for i = 1:numel(tok), fprintf('DEF %s\n', tok{i}{1}); end
tok = regexp(s, '(kReflex *= *[^;]+;)', 'tokens');
for i = 1:numel(tok), fprintf('DEF %s\n', tok{i}{1}); end
close_system('ArmReflexGUI', 0);
end
