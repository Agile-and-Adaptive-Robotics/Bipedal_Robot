function back20(mode,pack)
if nargin<2,pack=false;end
stem='back';if pack,stem='bundle';end
% Joint angle sweep for the right lumbar actuator, independent copies.
[C,kin,base,~,~,cases,v]=context20();
t=readtable(fullfile(base,'PathAudit','target_2d.csv'));
rng(962,'twister');tm=tic;
if strcmp(mode,'search')
 t=t(ismember(t.E,[-20 -10 0 10 15])&ismember(t.B,[-15 0 15]),:);
end
H=[t.human_E t.human_B];n=height(t);qs=cell(1,n);aE=zeros(n,3);aB=aE;
for j=1:n
 e=t.E(j);b=t.B(j);
 R=[cosd(e) -sind(e) 0;sind(e) cosd(e) 0;0 0 1]*[1 0 0;0 cosd(b) -sind(b);0 sind(b) cosd(b)];
 qs{j}=struct('T',[R [-.1007;.0815;0];0 0 0 1]);aE(j,:)=[0 0 1]*R;aB(j,:)=[1 0 0];
end
qg=struct('passIdx',1,'qList',{qs});
if strcmp(mode,'search')
 best=cell(1,3);bestScore=Inf(1,3);
 hist=[stem '_search.csv'];
 cap=945;if pack,cap=360;prev=load('back_shortlist.mat');end
 fid=fopen(hist,'w');fprintf(fid,'iteration,G,score,active,min_count,load_ratio,rest_mm,tendon_mm,extension_arm_mm,clock,gap_mm\n');fclose(fid);
 for i=1:cap
    if pack && toc(tm)>300,break,end
    g=mod(i-1,3)+1;cs=cases{g};x=v.x(:);
    if i>3
      if i<=36 || rand<.21
          x([1 2 4 5])=2*rand(4,1)-1;x([3 6])=5+30*rand(2,1);x(8)=cs.lb(8)+rand*.17;
      elseif ~isempty(best{g})
          last=best{g};x=last.x;
          sigma=10^(-2+2*rand);
          x(1:8)=x(1:8)+randn(8,1).*sigma.*[.54;.54;9;.54;.54;9;0;.074];
      end
    end
    spin=0;gap=NaN;
    if pack
      if i<=54 || isempty(best{g}) || rand<.18
        last=prev.best{g};x=last.x;spin=mod(20*floor((i-1)/3),360);
      else
        last=best{g};x=last.x;spin=last.clock+randn*35;
      end
      if i>27
          a=rand*.33;x(1:8)=x(1:8)+a*randn(8,1).*[.72;.72;5;.72;.72;5;0;.055];
      end
      if rand<.65 || i<=54,x([3 6])=35;end
    end
    x=max(cs.lb(:),min(cs.ub(:),x));P=fr_locForPass(C,cs,fr_unpackX(cs,x),kin,1);
    L=cellfun(@(q)norm(P(1,:)'-q.T(1:3,:)*[P(2,:) 1]'),qs);
    slack=0;
    if i>3
       if rand<.48 && ~isempty(best{g}),slack=best{g}.slack+.002*randn;else,slack=-.0007+.008*rand;end
    end
    if pack,slack=last.slack+(.0009*randn)*(i>54);end
    x(7)=10*(max(L)-v.Xi0-2*v.fitting-.1*x(8)+slack);
    if x(7)<cs.lb(7)||x(7)>cs.ub(7),continue,end
    r=calc(x,g);r.slack=slack;
    if pack
       r.clock=spin;
       if r.loadRatio<1/12,continue,end
       [gap,overlap]=clearance(cs,r,t);
       r.score=r.score+5000*max(0,.001-gap)+5000*max(0,overlap);
       r.gap=gap;r.overlap=overlap;
    end
    fid=fopen(hist,'a');fprintf(fid,'%d,%d,%.12g,%d,%d,%.9g,%.5g,%.5g,%.6g,%.3f,%.4g\n',i,g,r.score,nnz(r.active),r.count,r.loadRatio,100*x(7),100*x(8),r.arm,spin,1000*gap);fclose(fid);
    if r.score<bestScore(g)
       bestScore(g)=r.score;best{g}=r;save([stem '_incumbents.mat'],'best');
       if pack,checkpoint(sprintf('Bundle G%d n%d gap %.3f mm overlap %.3f mm score %.2f',g,r.count,gap*1000,overlap*1000,r.score));end
    end
    if mod(i,90)==0,checkpoint(sprintf('Lumbar %d, scores %s, %.1f s',i,mat2str(bestScore,5),toc(tm)));end
    if i>=270 && (min(bestScore)<4.0 || toc(tm)>250),break,end
 end
 save([stem '_shortlist.mat'],'best');checkpoint(sprintf('%s search complete at %d in %.1f s',stem,i,toc(tm)));
else
 s=load([stem '_shortlist.mat']);scores=Inf(1,3);for ii=1:3,if ~isempty(s.best{ii}),scores(ii)=s.best{ii}.score;end,end;[~,g]=min(scores);b=s.best{g};
 r=calc(b.x,g);
 cs=fr_densePilotCase(C,kin,cases{g});cs.seed.nBPA=r.count;
 if pack
    cs.bundleClock_deg=b.clock;r.clock=b.clock;
    j=ismember(t.E,-20:2.5:15)&ismember(t.B,-15:2.5:15);
    [r.gap,r.overlap]=clearance(cs,r,t(j,:));r.clearance_poses=nnz(j);
 end
 [~,obj]=fr_objective(C,cs,kin,r.x,'compliant',struct('quiet',true,'envelopes',{{}}));
 r.secondary_sweep_violation=obj.violation;r.violator=obj.topViolator;
 W=(1-.5*ismember(t.E,[-20 15])).*(1-.5*ismember(t.B,[-15 15]));W=W/sum(W);
 t.active=r.active;t.robot_E=r.unit(:,1)*r.count;t.robot_B=r.unit(:,2)*r.count;t.F_N=r.F*r.count;t.strain=r.strain;t.L=r.length;
 t.met_E=r.active & sign(H(:,1)).*t.robot_E>=abs(H(:,1))-1e-6;t.met_B=r.active & sign(H(:,2)).*t.robot_B>=abs(H(:,2))-1e-6;
 r.pct=100*W'*[r.active t.met_E t.met_B (t.met_E&t.met_B)];
 r.min_margin=min(r.unit.*sign(H)*r.count-abs(H),[],1);r.elapsed=toc(tm);
 if strcmp(mode,'verify')
   old=load([stem '_dense.mat']);assert(isequaln(old.t,t)&&isequaln(rmfield(r,'elapsed'),rmfield(old.r,'elapsed')));checkpoint([stem ' fresh replay exact.']);
 else
   save([stem '_dense.mat'],'t','r','obj');writetable(t,[stem '_dense.csv']);
   d=rmfield(r,{'unit','F','active','strain','length'});fid=fopen([stem '_summary.json'],'w');fprintf(fid,'%s',jsonencode(d,'PrettyPrint',true));fclose(fid);
   checkpoint(sprintf('Lumbar %d poses, G%d n%d, percent %s, violation %g. %.1f s',n,g,r.count,mat2str(r.pct,5),obj.violation,r.elapsed));
 end
end
function [gap,overlap]=clearance(cand,w,data)
 cand.bundleClock_deg=w.clock;cand.seed.nBPA=w.count;
 dd=fr_unpackX(cand,w.x);list=cell(1,height(data));
 for h=1:height(data)
    q=kin.qDefault;q.lumbar_extension=deg2rad(data.E(h));q.lumbar_bending=deg2rad(data.B(h));list{h}=q;
 end
 [me,ma]=fr_mechBuild(C,cand,dd,kin,'compliant',struct('passIdx',1,'qList',{list}));
 caps=fr_sleevePrimitives(C,cand,dd,kin,me,ma);
 ob=fr_obstacles(C,cand,ma.loc,ma.rowBodies,kin,list,{},caps);
 gap=ob.boneMargin;overlap=fr_bundlePenetration(caps);
end
function result=calc(x,gg)
 cc=cases{gg};cc.passes{1}.T1=@(~,q)q.T;cc.passes{1}.T2=@(~,~)eye(4);
 m=fr_mechBuild(C,cc,fr_unpackX(cc,x),kin,'compliant',qg);c=m.cell;
 w=c.Torque_ins(:,:,1,1);F=m.Ftendon(:);strain=m.strain_p(:);
 ok=isfinite(F)&F>1e-6&~m.PulleySlack(:)&~m.PulleyInfeasible(:)&strain>=0&strain<=.24&all(isfinite(w),2);
 U=[sum(w.*aE,2) sum(w.*aB,2)];U(~ok,:)=0;
 ratio=U.*sign(H)./max(1e-6,abs(H));z=min(ratio,[],'all');count=min(12,ceil(1/max(z,1e-6)));
 score=200*mean(~ok)+1/max(.035,z)+18*mean(max(0,.1-ratio),'all');
 result=struct('x',x,'G',gg,'count',count,'loadRatio',z,'score',score,'unit',U,'active',ok,'F',F,'strain',strain,'length',c.MuscleLength(:,1),'points_m',m.loc,'arm',1000*mean(U(:,1)./max(F,1e-6)));
end
end
