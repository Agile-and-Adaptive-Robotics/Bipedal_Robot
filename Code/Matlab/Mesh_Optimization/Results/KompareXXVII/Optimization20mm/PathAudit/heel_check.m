function heel_check()
% Reinterpret the stored endpoint as a calcaneus location at neutral subtalar.
% Moving it to another physical point is a sensitivity test, not a frame change
% preserving the physical endpoint. Preserve every other model input.
here=fileparts(mfilename('fullpath'));base=fileparts(here);
mo=fileparts(fileparts(fileparts(base)));
addpath(fullfile(mo,'Functional_Routing_20261027','campaign_20261103'));C=fr_setup();
kin=fr_kinematics(C.osimStock);T=fr_chainT(kin,kin.qDefault,'calcn_r','talus_r');
v=load(fullfile(base,'med_gas_r_optimized_verified.mat'),'result');v=v.result;
s=load(v.source,'spec','g');o=s.g.obj;
ax=s.spec.kin.axes(2,:);ax=reshape(ax/norm(ax),1,3,1);
H=v.target_Nm;w=[.5;1;1;1;.5];W=(w*w')/16;
cfg=s.spec.pulley;cfg.nPulleyBPA=[v.count v.count];cfg.tackleLineParts=v.tackle;cfg.gain=v.tackle;
r=struct([]);
for j=1:2
    if j==1,P=v.start_points_m;else,P=v.points_m;end
    old=P(end,:);p=T*[old 1]';P(end,:)=p(1:3)';
    b=BiPam_pulley2_20261022(o.Name,P,v.cross,20,o.TransformationMat,v.L0,v.kmax,v.tendon,v.fitting,v.pressure,v.Xi0,v.Xi1,v.Xi2,v.wraps,cfg);
    ft=reshape(b.segTension(:,2),size(H));
    J=reshape(sum(b.Torque_ins(:,:,:,2).*ax,2),size(H));
    st=b.sContraction/v.L0;
    ok=~b.PulleySlack & ~b.PulleyInfeasible & ft>1e-6 & isfinite(J) & st>=-1e-9 & st<=.24+1e-9;
    J(~ok)=0;hit=ok & J.*sign(H)>=abs(H)-1e-6;
    r(j).shift_mm=(P(end,:)-old)*1000;r(j).active=nnz(ok);r(j).hits=nnz(hit);
    r(j).active_pct=100*sum(W(ok));r(j).met_pct=100*sum(W(hit));
    r(j).torque=J;r(j).length=b.MuscleLength;r(j).slack=b.PulleySlack;r(j).infeas=b.PulleyInfeasible;
    fprintf('case %d active %d, met %d, weighted %.3f and %.3f percent\n',j,r(j).active,r(j).hits,r(j).active_pct,r(j).met_pct);
end
fid=fopen(fullfile(here,'heel_check.json'),'w');fprintf(fid,'%s\n',jsonencode(r,'PrettyPrint',true));fclose(fid);
fid=fopen(fullfile(here,'CHECKPOINT.md'),'a');fprintf(fid,'- Saved medial gastrocnemius heel-frame sensitivity check with the same 12 actuators.\n');fclose(fid);
end
