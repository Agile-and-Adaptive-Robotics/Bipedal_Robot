function installation(verify)
% Is the apparent lumbar capacity dependent on a short installed cable train?
if nargin==0,verify=false;end
[C,kin,base,~,~,cases,~]=context20();saved=load('rail_best.mat');
t=readtable(fullfile(base,'PathAudit','target_2d.csv'));
t=t(ismember(t.E,-20:2.5:15)&ismember(t.B,-15:2.5:15),:);
n=height(t);qs=cell(1,n);actual=cell(1,n);aE=zeros(n,3);aB=aE;
for j=1:n
 e=t.E(j);b=t.B(j);
 R=[cosd(e) -sind(e) 0;sind(e) cosd(e) 0;0 0 1]*[1 0 0;0 cosd(b) -sind(b);0 sind(b) cosd(b)];
 qs{j}=struct('T',[R [-.1007;.0815;0];0 0 0 1]);aE(j,:)=[0 0 1]*R;aB(j,:)=[1 0 0];
 qu=kin.qDefault;qu.lumbar_extension=deg2rad(e);qu.lumbar_bending=deg2rad(b);actual{j}=qu;
end
qg=struct('passIdx',1,'qList',{qs});
[~,frames]=fr_locForPass(C,cases{2},fr_unpackX(cases{2},saved.layout(1).x),kin,1);
z=[];perPose=[];metrics=[];
for run=1:2
 tau=zeros(n,2);live=true(n,1);caps=cell(1,n);
 for i=1:6
    v=saved.layout(i);cc=cases{v.G};cc.seed.nBPA=1;x=v.x;
    cc.passes{1}.T1=@(~,q)q.T;cc.passes{1}.T2=@(~,~)eye(4);
    L=cellfun(@(q)norm(v.points(1,:)'-q.T(1:3,:)*[v.points(2,:) 1]'),qs);
    fit=cc.fittingLength;assert(abs(fit-.008)<1e-8);
    if run==2,x(7)=10*(max(L)-2*fit-C.Xi.Xi0_flx-x(8)/10);end
    assert(x(7)>=cc.lb(7)&&x(7)<=cc.ub(7));
    dc=fr_unpackX(cc,x);arg=qg;arg.resolvedRoute=struct('points',v.points,'frames',{frames});
    [me,meta]=fr_mechBuild(C,cc,dc,kin,'compliant',arg);
    m=me.cell;F=me.Ftendon(:);s=me.strain_p(:);w=m.Torque_ins(:,:,1,1);
    assert(max(abs(L(:)-m.MuscleLength(:,1)))<1e-9);
    ok=F>1e-6&isfinite(F)&~me.PulleySlack(:)&~me.PulleyInfeasible(:)&s>=0&s<=.24&all(isfinite(w),2);
    a=[sum(w.*aE,2) sum(w.*aB,2)];a(~ok,:)=0;tau=tau+a;live=live&ok;
    meta.qg.qList=actual;parts=fr_sleevePrimitives(C,cc,dc,kin,me,meta);
    ob=fr_obstacles(C,cc,v.points,frames,kin,actual,{},parts);
    for h=1:n,cap=parts{h};cap.branch=i;caps{h}=[caps{h} cap];end
    [maxL,k]=max(L);short=maxL-2*fit-C.Xi.Xi0_flx-dc.L0-dc.tendon;
    gamma=m.gama(k);stroke=m.sContraction(k);
    assert(abs(m.deltaL(k,1,m.ActiveCrossing))<1e-8);
    % Required net displacement other than tendon stretch at the reference.
    restMove=short+stroke-gamma/v.G;
    restGap=min(L)-dc.L0-2*fit;
    liveGap=min(L(:)-me.sleeveLength_m(:)-2*fit);
    z=[z;run i v.G 1e3*[dc.L0 dc.tendon maxL min(L) short stroke gamma/v.G restMove restGap liveGap ob.boneMargin] nnz(ok)]; %#ok<AGROW>
 end
 human=[t.human_E,t.human_B];margin=tau.*sign(human)-abs(human);hit=live&all(margin>=-1e-6,2);
 perPose=[perPose;run*ones(n,1),t.E,t.B,human,tau,live,hit]; %#ok<AGROW>
 pen=fr_bundlePenetration(caps);
 metrics=[metrics;run nnz(live) nnz(hit) min(margin,[],1) 1000*pen]; %#ok<AGROW>
 checkpoint(sprintf('Install %d, live %d/%d, both %d, margins %s Nm, max overlap %.3f mm',run,nnz(live),n,nnz(hit),mat2str(min(margin),5),1000*pen));
end
if verify
 old=load('installation.mat');assert(isequaln(old.z,z)&&isequaln(old.perPose,perPose)&&isequaln(old.metrics,metrics));checkpoint('Installation sensitivity fresh repeat exact.');
else
 save('installation.mat','z','perPose','metrics');
 writetable(array2table(z,'VariableNames',{'case_id','hole','G','L0_mm','tendon_mm','max_mm','min_mm','short_mm','stroke_ref_mm','stretch_over_G_mm','other_offset_mm','min_rest_gap_mm','min_live_gap_mm','extra_bone_gap_mm','n_active'}),'installation.csv');
 writetable(array2table(perPose,'VariableNames',{'case_id','extension_deg','bending_deg','human_E','human_B','robot_E','robot_B','all_active','met'}),'installation_poses.csv');
 writetable(array2table(metrics,'VariableNames',{'case_id','n_live','n_met','min_E_Nm','min_B_Nm','max_overlap_mm'}),'installation_metrics.csv');
end
end
