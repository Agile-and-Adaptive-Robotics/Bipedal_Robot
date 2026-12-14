function probe20()
home=fileparts(mfilename('fullpath')); k=fileparts(home); mo=fileparts(fileparts(k));
addpath(fullfile(mo,'Functional_Routing_20261027','campaign_20261103'));
C=fr_setup(); kin=fr_kinematics(C.osimStock);
T=readtable(fullfile(k,'Sources','Table412','route_configurations.csv'),'TextType','string');
fprintf('%s\n',version)
for j=find(T.diameter_saved_mm==40 & T.side=="optimized")'
 s=load(T.mat_file(j)); o=s.g.obj;
 fprintf('%s %d %d; base L=%.3f t=%.3f s=%.3f xi=%.3f np=%d.\n',T.site(j),s.surveyMeta.slot,s.surveyMeta.G,o.RestingL,o.TendonL,o.Kmax,o.Xi0,o.NPulleyBPA(1))
 tic
 for ii=1:3
 b=BiPam_pulley2_20261022(o.Name,o.Location,o.Cross,20,o.TransformationMat,o.RestingL,o.RestingL*.76,o.TendonL,o.FittingLength,o.Pressure,o.Xi0,o.Xi1,o.Xi2,o.Wraps,s.spec.pulley);
 end
 fprintf('%.3f s/probe. valid = %d \n',toc/3,nnz(~b.PulleySlack & ~b.PulleyInfeasible));
end
A=load(fullfile(k,'Slide57','erector_rerun','erector_n4_g1_compliant.mat'));
cs=A.cs; d=A.d; x=[reshape(d.uv',[],1);d.L0*10;d.tendon*10;d.seriesSplit];
ds=fr_densePilotCase(C,kin,cs);
for ii=1:2
 tic
 [z,rr]=fr_objective(C,ds,kin,x,'compliant',struct('quiet',true,'envelopes',{{}}));
 fprintf('%.3fs %.4g obj feasible %d tau=%.4f\n',toc,z,rr.feasible,rr.tauPrimary(1));
end
end
