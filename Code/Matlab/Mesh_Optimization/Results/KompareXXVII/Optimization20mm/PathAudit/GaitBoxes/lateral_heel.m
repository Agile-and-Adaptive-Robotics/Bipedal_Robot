function lateral_heel(verify)
% Hold the lateral gastrocnemius hardware fixed. Substitute the calcaneus
% attachment in the ankle-centered model and grade the resulting tension.
here=fileparts(mfilename('fullpath'));
k=fileparts(fileparts(fileparts(here)));
mo=fileparts(fileparts(k));
camp=fullfile(mo,'Functional_Routing_20261027','campaign_20261103');
addpath(camp);
C=fr_setup();
kin=fr_kinematics(C.osimStock);
T=fr_chainT(kin,kin.qDefault,'calcn_r','talus_r');
assert(norm(T(1:3,4)-[-.04877;-.04195;.00792])<1e-10);
A=readtable(fullfile(k,'route_configurations.csv'),'TextType','string');
r=A(A.site=="lat_gas_r" & A.side=="optimized",:);
[~,fn,ext]=fileparts(r.mat_file(1));
S=load(fullfile(mo,'Results','BiPulley_surveys',fn+ext));
o=S.g.obj;
P=o.Location;
assert(norm(P(end,:)-[0 .031 -.005])<1e-10 && S.surveyMeta.slot==2);
v=T*[P(end,:) 1]';P(end,:)=v(1:3)';
axis=S.spec.kin.axes(2,:);axis=reshape(axis/norm(axis),1,3,1);
c=BiPam_pulley2_20261022(o.Name,P,o.Cross,o.Diameter,o.TransformationMat,o.RestingL,o.Kmax,o.TendonL,o.FittingLength,o.Pressure,o.Xi0,o.Xi1,o.Xi2,o.Wraps,S.spec.pulley);
H=S.tauHuman;
tau=reshape(sum(c.Torque_ins(:,:,:,2).*axis,2),size(H));
force=reshape(c.segTension(:,2),size(H));strain=c.sContraction/o.RestingL;
active=~c.PulleySlack & ~c.PulleyInfeasible & force>1e-6 & isfinite(tau) & strain>=-1e-9 & strain<=.24+1e-9;
tau(~active)=0;
met=active & tau.*sign(H)>=abs(H)-1e-6;
assert(all(S.dom,'all'));
[q,a]=ndgrid(linspace(-120,10,5),linspace(-50,20,5));
t=table(q(:),a(:),H(:),S.g.tauB(:),S.g.meet(:),tau(:),active(:),met(:),force(:),strain(:),'VariableNames',{'knee_deg','ankle_deg','human_Nm','archived_Nm','archived_met','heel_Nm','heel_active','heel_met','heel_force_N','heel_strain'});
out=fullfile(here,'lateral_heel.mat');
if verify
    original=load(out);assert(isequaln(t,original.t)&&isequaln(P,original.P));
    note='Exact fresh MATLAB repeat.';
else
    save(out,'t','P','T');writetable(t,fullfile(here,'lateral_heel.csv'));note='Saved first test.';
end
msg=sprintf('Lateral gastrocnemius, %d BPAs. Archived %d/25 met. Heel %d/25 active and %d/25 met. %s',r.nBPA(1),nnz(S.g.meet),nnz(active),nnz(met),note);
disp(msg)
fid=fopen(fullfile(here,'CHECKPOINT.md'),'a');fprintf(fid,'- %s\n',msg);fclose(fid);
end
