function app=open_reflex(whichJoint,visible)
% Open the editable SNSGui neural circuit. The layout extension also shows
% the measured mechanical signals, independent of the caller's directory.
if nargin<1,whichJoint='knee';end
if nargin<2,visible=true;end
here=fileparts(mfilename('fullpath'));
addpath(here,fullfile(here,'native'),fullfile(here,'native','gui'));
whichJoint=char(whichJoint);

if ismember(whichJoint,{'knee','arm_ii'}), source=fullfile(here,[whichJoint '.json']);
else,source=whichJoint;end
app=ReflexCanvas(source,visible);
end

