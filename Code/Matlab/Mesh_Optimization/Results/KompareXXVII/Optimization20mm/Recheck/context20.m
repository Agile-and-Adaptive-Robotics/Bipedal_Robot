function [C,kin,base,k,cam,cs,v]=context20(inspect)
here=fileparts(mfilename('fullpath'));base=fileparts(here); k=fileparts(base);
r=fileparts(k);mo=fileparts(r);addpath(fullfile(mo,'Functional_Routing_20261027','campaign_20261103'));
C=fr_setup();kin=fr_kinematics(C.osimStock);
v=load(fullfile(base,'ercspn_r_trim_verified.mat'),'result');v=v.result;
cam=load(fullfile(r,'Vas_Pam_20mm_Result_cam_20261014_0416.mat'),'ctxCamBest','predBest');
for j=1:3
    tmp=load(fullfile(k,'Slide57','erector_rerun',sprintf('erector_n4_g%d_compliant.mat',j)),'cs');
    cs{j}=tmp.cs;
end
if nargin==0,return;end
kp=fr_robotKneeContext(C,kin);reg=kp.robotKnee;
disp('robot raw, gait2392 home, adapter');disp(fr_robotKneeT(reg,0)/reg.adapter);disp(fr_robotKneeT(reg,0));disp(reg.adapter)
disp([cs{1}.lb(:),v.x(:),cs{1}.ub(:)]);disp(cs{2}.txConfig);disp(v.fitting)
disp(fieldnames(cam.ctxCamBest));disp(fieldnames(cam.predBest.routeInfo))
disp([min(cam.ctxCamBest.phiD) max(cam.ctxCamBest.phiD)]);disp(C.osimStock)
q=kin.qDefault; q.knee_angle_r=0;disp(fr_chainT(kin,q,'calcn_r','talus_r'));
end
