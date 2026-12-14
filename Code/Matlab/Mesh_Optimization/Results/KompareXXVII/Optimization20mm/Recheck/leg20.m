function leg20(kind,mode)
% Compare one individual vastus with the cam and one biarticular calf line.
% A fixed straight BPA bay is charged two end fittings in every design.
[C,~,~,~,c]=context20();S=load('stations.mat');ref=jsondecode(fileread('registration.json'));
cam=strcmp(kind,'cam');rng(487+cam,'twister');tm=tic;
if cam
    low=[.040 -.116 -.025 -.030];high=[.107 -.010 .025 .030];seed=[.071 -.05 0 0];
elseif strcmp(kind,'semi')
    low=[-.110 -.090 -.114 -.230 -.112 -.468 -.125 -.105];
    high=[-.025 .008 -.030 -.060 .023 -.354 .010 -.016];
    seed=[-.0553 -.0369 -.061 -.117 -.044 -.410 -.049 -.052];
else
    low=[-.093 -.050 -.156 -.098 -.104 .020 -.018 -.017];
    high=[.010 .056 -.047 -.005 .010 .082 .015 .018];
    seed=[0 0 -.09 -.061 -.045 .065 0 0];
end
if strcmp(mode,'search')
    best=[];bestG=cell(1,3);file=[kind '_trials.csv'];fp=fopen(file,'w');
    fprintf(fp,'i,G,score,count,active,met,load_ratio,bay_mm,rest_mm,tendon_mm,xi_extra_mm');fprintf(fp,',x%d',1:numel(seed));fprintf(fp,'\n');fclose(fp);
    stats=zeros(3,1);cap=465;
    for i=1:cap
        if toc(tm)>275,break,end
        g=mod(i-1,3)+1;
        if i<=3,x=seed;
        elseif i<32 || isempty(bestG{g}) || rand<.29,x=low+rand(size(seed)).*(high-low);
        else
            parent=bestG{g};if rand<.22 && ~isempty(best),parent=best;end
            x=parent.x+randn(size(seed)).*(high-low)*10^(-2+1.55*rand);
        end
        x=max(low,min(high,x)); K=legPaths(kind,x,S,ref,c,C,false);
        if K.fitWarning,continue,end
        if cam
            idx=unique([1:5:numel(K.q) numel(K.q) find(islocalmin(K.arm))' find(islocalmax(K.length))']);
        else
            idx=1:numel(K.q);
        end
        usable=K.bay-2*K.fit;
        if usable<=.03,continue,end
        fill=1;extra=.001;
        if i>3
          fill=1-.13*rand;extra=-.003+.011*rand;
          if ~isempty(bestG{g})&&rand<.68
            extra=min(.009,max(-.006,bestG{g}.extra+.0016*randn));
            fill=min(1,max(.85,bestG{g}.fill+.035*randn));
          end
        end
        L=usable*fill;T=max(K.length)-2*K.fit-K.Xi-L+extra;
        if T<.025,continue,end
        rr=evaluate(K,idx,L,T,g,C,0);rr.x=x;rr.fill=fill;rr.extra=extra;rr.it=i;
        fp=fopen(file,'a');fprintf(fp,'%d,%d,%.10g,%d,%d,%d,%.8g,%.6g,%.6g,%.6g,%.6g',i,g,rr.score,rr.count,nnz(rr.active),nnz(rr.both),rr.ratio,K.bay*1000,L*1000,T*1000,extra*1000);fprintf(fp,',%.9g',x);fprintf(fp,'\n');fclose(fp);
        stats(g)=stats(g)+1;
        if isempty(bestG{g})||rr.score<bestG{g}.score,bestG{g}=rr;end
        if isempty(best)||rr.score<best.score
            best=rr;save([kind '_incumbent.mat'],'best','bestG');
            checkpoint(sprintf('%s %d G%d n%d active %d/%d, met %d, ratio %.4f',kind,i,g,rr.count,nnz(rr.active),numel(idx),nnz(rr.both),rr.ratio));
        end
        if i>=200 && best.ratio>=.55 && all(best.both),break,end
    end
    save([kind '_shortlist.mat'],'best','bestG','stats');
    checkpoint(sprintf('%s search %d trials in %.1fs',kind,sum(stats),toc(tm)));
    return
end
s=load([kind '_shortlist.mat']);allR=cell(1,3);allK=cell(1,3);
for g=1:3
  if isempty(s.bestG{g}),continue,end
  b=s.bestG{g}; K=legPaths(kind,b.x,S,ref,c,C,true);
  r=evaluate(K,1:numel(K.q),b.L,b.T,g,C,0);
  r.x=b.x;r.it=b.it;r.fitWarning=K.fitWarning;
  allR{g}=r;allK{g}=K;
end
if strcmp(mode,'verify')
  old=load([kind '_results.mat']);assert(isequaln(old.allR,allR)&&isequaln(old.allK,allK));
  checkpoint(sprintf('%s all finalists exact in fresh MATLAB process, %.1fs',kind,toc(tm)));return
end
save([kind '_results.mat'],'allR','allK','-v7');out=struct([]);
for g=1:3
 if isempty(allR{g}),continue,end
 r=allR{g};K=allK{g}; h=K.H; 
 if cam
  t=table(K.q,K.length,K.tangent_points,K.arm,h,r.tau,r.active,r.both,r.F,r.strain,'VariableNames',{'knee_deg','Lmt_m','contacts','arm_m','target_Nm','robot_Nm','active','met','N_per_line','strain'});
 else
  t=table(K.q,K.a,K.length,K.arm(:,1),K.arm(:,2),h(:,1),h(:,2),r.tau(:,1),r.tau(:,2),r.active,r.both,r.F,r.strain,'VariableNames',{'knee_deg','ankle_deg','Lmt_m','arm_knee_m','arm_ankle_m','knee_target_Nm','ankle_target_Nm','robot_knee_Nm','robot_ankle_Nm','active','met','N_per_line','strain'});
 end
 if strcmp(kind,'semi')
    t.Properties.VariableNames([2 4 5 6 7 8 9])={'hip_deg','arm_hip_m','arm_knee_m','hip_target_Nm','knee_target_Nm','robot_hip_Nm','robot_knee_Nm'};
 end
 writetable(t,sprintf('%s_G%d.csv',kind,g));
 tmp=rmfield(r,{'active','both','F','strain','tau','unit'});tmp.n=numel(K.q);tmp.active_n=nnz(r.active);tmp.both_n=nnz(r.both);
 tmp.arm_min_mm=min(K.arm)*1000;tmp.arm_max_mm=max(K.arm)*1000;
 tmp.margin=min(sign(h).*r.tau-abs(h),[],1);
 tmp.axes_met=sum(sign(h).*r.tau>=abs(h)-1e-6 & r.active,1);tmp.radius_mm=max(fr_diameter(C,'20',r.strain))/2;
 tmp.bay=K.bay;tmp.fit=K.fit;tmp.first=K.p0;tmp.second=K.p1;tmp.minL=min(K.length);tmp.maxL=max(K.length);
 if strcmp(kind,'calf'),tmp.heelFromAnkle=K.heel;tmp.femur=K.femur;end
 if strcmp(kind,'semi'),tmp.pelvis=K.pelvis;tmp.shank=K.shank;tmp.tail=K.tail;end
 out=[out;tmp]; %#ok<AGROW>
 checkpoint(sprintf('%s G%d, %d by 20 mm, active %d/%d met %d, smallest margins %s Nm',kind,g,r.count,nnz(r.active),tmp.n,nnz(r.both),mat2str(tmp.margin,4)));
end
fp=fopen([kind '_summary.json'],'w');fprintf(fp,'%s',jsonencode(out,'PrettyPrint',true));fclose(fp);
end
function r=evaluate(K,index,L,T,g,C,~)
% Equivalent variable length input as in fr_screenVastiCamBranches.
% Independently reeved parallel copies, each with both bracket compliances.
n=numel(index);geom=zeros(4,4,n,2);geom(:,:,1:2,2)=repmat(eye(4),1,1,2);
u=(K.p1-K.p0)/K.bay;
for k=1:n
    geom(:,:,k,1)=[eye(3) (K.p0+u*K.length(index(k)))';0 0 0 1];
end
cfg=struct('nPulleyBPA',[1 1],'gain',[g 1],'tackleLineParts',[g 1], ...
    'insertionBracketStiffness',[C.Xi.Xi1 C.Xi.Xi2 C.Xi.Xi1]);
m=BiPam_pulley2_xi3pose('independent_line',[K.p0;0 0 0],[2 2],20,geom,L,.76*L,T,K.fit,C.pressure,K.Xi,C.Xi.Xi1,C.Xi.Xi2,6,cfg,0,zeros(n,2));
f=m.Ftendon(:,1);s=m.sContraction(:,1)/L;ok=isfinite(f)&f>1e-6&~m.PulleySlack(:,1)&~m.PulleyInfeasible(:,1)&s>=0&s<=.24&~K.fitWarning;
f(~ok)=0;uTau=f.*K.arm(index,:);h=K.H(index,:);A=uTau.*sign(h)./max(abs(h),1e-6);z=min(A,[],'all');
counts=(1:12)';pass=sum(min(A,[],2)*counts'>=1-1e-10,1);
count=find(pass>=max(pass),1);
if max(pass)==0,count=12;end
tau=uTau*count;both=all(tau.*sign(h)>=abs(h)-1e-6,2)&ok;
score=1000*mean(~ok)+300*mean(~both)+100*mean(max(0,1-12*A),'all')+min(24,1/max(z,.01))+.05*count;
r=struct('G',g,'L',L,'T',T,'count',count,'ratio',z,'score',score,'tau',tau,'both',both,'active',ok,'unit',uTau,'F',f,'strain',s,'hitsByCount',pass);
end
