function cam_fixed_insertion(verify,adjustCable)
% One controlled substitution into the seven-line Recheck trial.
% Keep its fixed femoral guide, solver, transmission, and cable lengths.
if nargin<1,verify=false;end
if nargin<2,adjustCable=false;end
stem='cam_fixed_insertion';
if adjustCable,stem='cam_fixed_cable';end
here=fileparts(mfilename('fullpath')); recheck=fullfile(fileparts(here),'Recheck');
addpath(recheck);
[C,~,~,~,cam]=context20();
S=load(fullfile(recheck,'stations.mat'));
old=load(fullfile(recheck,'cam_results.mat'),'allK','allR');
r=old.allR{3};original=old.allK{3};
assert(r.count==7 && r.G==3 && C.pressure==620);
v=r.x;v(3:4)=0;
if adjustCable
    previous=load(fullfile(here,'cam_fixed_insertion.mat'),'K');
    K=previous.K;
    delta=K.length(:)-original.length(:);
    assert(max(delta)-min(delta)<1e-12);
    % Both terminal points share t1. Only the length of the final span changes.
    p8=cam.predBest.routeInfo.seed20(8,:)';
    change=r.x(3:4);
    dT=norm(tip0(cam)-p8)-norm(tip0(cam)+[change(:);0]-p8);
    assert(max(abs(dT-delta))<1.e-12);
    r.T=r.T+dT;
else
    K=legPaths('cam',v,S,[],cam,C,true);
end
n=numel(K.q);
assert(n==121 && isequal(K.q,original.q) && isequal(K.H,original.H));
assert(isequal(K.p0,original.p0) && isequal(K.p1,original.p1));
tip=cam.predBest.pEnd(:);assert(isequal(tip,cam.predBest.p9(:)));
% Verify that the final point follows the same shank station at every pose.
for j=1:n
    ref=S.robot(:,:,2*j-1)*[tip;1];
    assert(norm(K.P{j}(end,1:2)'-ref(1:2))<1.e-9);
end
% Same equivalent-length mechanics as leg20/evaluate, with count held fixed.
geom=zeros(4,4,n,2);geom(:,:,1:2,2)=repmat(eye(4),1,1,2);
u=(K.p1-K.p0)/K.bay;
for k=1:n
    geom(:,:,k,1)=[eye(3) (K.p0+u*K.length(k))';0 0 0 1];
end
cfg=struct('nPulleyBPA',[1 1],'gain',[r.G 1],'tackleLineParts',[r.G 1], ...
    'insertionBracketStiffness',[C.Xi.Xi1 C.Xi.Xi2 C.Xi.Xi1]);
m=BiPam_pulley2_xi3pose('independent_line',[K.p0;0 0 0],[2 2],20,geom,r.L,.76*r.L,r.T,K.fit,C.pressure,K.Xi,C.Xi.Xi1,C.Xi.Xi2,6,cfg,0,zeros(n,2));
f=m.Ftendon(:,1);st=m.sContraction(:,1)/r.L;
slack=m.PulleySlack(:,1);infeasible=m.PulleyInfeasible(:,1);
ok=isfinite(f)&f>1e-6&~slack&~infeasible&st>=0&st<=.24&~K.fitWarning;
f(~ok)=0;capacity=f.*K.arm(:)*r.count;
margin=sign(K.H(:)).*capacity-abs(K.H(:));hit=ok & margin>=-1.e-6;
t=table(K.q(:),K.H(:),original.length(:),K.length(:),r.tau(:),capacity,K.arm(:),f,st,slack,infeasible,ok,hit,margin, ...
    'VariableNames',{'knee_deg','target_Nm','moved_length_m','fixed_length_m','moved_Nm','fixed_Nm','fixed_arm_m','tendon_N_per_line','strain','slack','infeasible','active','met','margin_Nm'});
if adjustCable
    t.L_mt_m=K.length(:); t.L0_m=repmat(r.L,n,1);
    t.L_m_m=r.L*(1-st);t.L_m_m(~ok)=NaN;
    t.tendon_m=repmat(r.T,n,1);
end
msg=sprintf('Fixed P9. %d/%d active, %d met. Slack %d, infeasible %d, fit warning %d, minimum margin %.5f Nm.',nnz(ok),n,nnz(hit),nnz(slack),nnz(infeasible),K.fitWarning,min(margin));
if adjustCable,msg=sprintf('%s Tendon %.8f mm.',msg,1000*r.T);end
if verify
    first=load(fullfile(here,[stem '.mat']));
    assert(isequaln(K,first.K)&&isequaln(t,first.t)&&isequaln(first.tip,tip));
    msg=[msg ' Exact fresh MATLAB repeat.'];
else
    save(fullfile(here,[stem '.mat']),'K','t','tip','v','-v7');
    writetable(t,fullfile(here,[stem '.csv']));
end
for folder={here,fileparts(here)}
    fid=fopen(fullfile(folder{1},'CHECKPOINT.md'),'a');fprintf(fid,'- %s %s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')),msg);fclose(fid);
end
disp(msg)
end
function p=tip0(cam)
p=cam.predBest.pEnd(:);
end
