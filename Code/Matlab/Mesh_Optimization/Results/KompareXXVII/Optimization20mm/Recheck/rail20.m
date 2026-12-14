function rail20(mode,part)
if nargin<2,part=0;end
% A physical bank of separate straight lines on two proposed mounting rails.
% The rail holes share a pitch, but each actuator has a unique force solve.
[C,kin,base,~,~,cases,~]=context20();tm=tic;
c=jsondecode(fileread('bundle_summary.json'));P=c.points_m;
t=readtable(fullfile(base,'PathAudit','target_2d.csv'));
if strcmp(mode,'search')
 t=t(ismember(t.E,[-20 -10 0 10 15])&ismember(t.B,[-15 0 15]),:);
elseif strcmp(mode,'check')
 t=t(ismember(t.E,-20:2.5:15)&ismember(t.B,-15:2.5:15),:);
end
H=[t.human_E t.human_B];n=height(t);qs=cell(1,n);actual=cell(1,n);aE=zeros(n,3);aB=aE;tr=zeros(3,4,n);
for j=1:n
 e=t.E(j);b=t.B(j);
 R=[cosd(e) -sind(e) 0;sind(e) cosd(e) 0;0 0 1]*[1 0 0;0 cosd(b) -sind(b);0 sind(b) cosd(b)];
 qs{j}=struct('T',[R [-.1007;.0815;0];0 0 0 1]);tr(:,:,j)=qs{j}.T(1:3,:);aE(j,:)=[0 0 1]*R;aB(j,:)=[1 0 0];
 qu=kin.qDefault;qu.lumbar_extension=deg2rad(e);qu.lumbar_bending=deg2rad(b);actual{j}=qu;
end
qg=struct('passIdx',1,'qList',{qs});
[~,frames]=fr_locForPass(C,cases{2},fr_unpackX(cases{2},c.x),kin,1);
if strcmp(mode,'search')
  % 2 x 3 positions. The near corner stays adjacent to the original bracket.
  % Search the posterior and lateral outreach, and size each line separately.
  fid=fopen('rail_trials.csv','w');fprintf(fid,'layout,hole,G,preload,rest,tendon,gap,fit,active,score\n');fclose(fid);
  bestScore=Inf;
  for row=1:12
    if row<=6 && isfile('rail_first.csv'),continue,end
    pitch=[.035 .039 .041 .037 .038 .040];post=[.014 .023 .030 .019 .024 .014];lat=[.005 .012 .003 -.007 .003 .018];
    layout=[];failed=false;
    for j=1:6
       if row<=6
           off=[-post(row) 0 lat(row)]+[-floor((j-1)/3) 0 mod(j-1,3)]*pitch(row);
       else
           h=row-6;step=[.032 .032 .033 .032 .034 .033];phi=[0 8 -8 -8 0 10];dx=[.008 .015 .011 .009 .003 .008];dz=[-.011 -.018 -.013 -.010 -.020 -.017];
           off=[dx(h) 0 dz(h)]+[-floor((j-1)/3) 0 mod(j-1,3)]*step(h)*[cosd(phi(h)) 0 -sind(phi(h));0 1 0;sind(phi(h)) 0 cosd(phi(h))];
           off=repmat(off,2,1);if h>2,off(:,2)=[-.013;.020];end
       end
       pts=P+off;U=reshape(pagemtimes(tr,[pts(2,:) 1]'),3,[])';L=vecnorm(U-pts(1,:),2,2);
       best=Inf;
       for G=[2 3 1]
        for bias=[.028 .040 .050 .058 .065]
          tendon=max(.0063,max(L)-min(L)-C.Xi.Xi0_flx-bias+.001);
          if tendon>.0525,continue,end
          x=c.x(:);x(7)=10*(max(L)-.016-C.Xi.Xi0_flx-tendon-bias);x(8)=tendon*10;
          if x(7)<.5384||x(7)>3.3648,continue,end
          d=one(pts,x,G);s=200*mean(~d.ok)+100*max(0,.5-min(d.tau./H,[],'all')*6)-mean(d.tau./H,'all')-min(d.tau./H,[],'all');
          if nnz(d.ok)==n
             s=max(abs(H)./max(.01,d.tau),[],'all')+.025*G+1000*max(0,-d.gap);
          end
          fid=fopen('rail_trials.csv','a');fprintf(fid,'%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%.8g\n',row,j,G,bias,x(7)*.1,tendon,d.gap,d.fit,nnz(d.ok),s);fclose(fid);
          if s<best,best=s;pick=d;end
        end
       end
       if isinf(best),failed=true;break,end
       layout=[layout pick]; %#ok<AGROW>
    end
    if failed,continue,end
    m=grade(layout);metric=1000*(1-m.active)+1000*(1-m.met)+1000*max(0,-m.gap)+1000*m.overlap-sum(m.margin)/100;
    checkpoint(sprintf('Rail %d, active %.3f both %.3f gap %.2f mm overlap %.2f mm margins %s',row,m.active,m.met,m.gap*1e3,m.overlap*1e3,mat2str(m.margin,4)));
    save(sprintf('rail_%d.mat',row),'layout','m');
    if metric<bestScore,bestScore=metric;save('rail_best.mat','layout','m','row');end
    if (m.active==1 && m.met==1 && m.gap>.002 && m.overlap<1e-9)||toc(tm)>235,break,end
  end
  if isinf(bestScore),checkpoint('No complete rail within the bounds.');end
else
 if ~isfile('rail_best.mat'),checkpoint('No rail candidate eligible.');return,end
 old=load('rail_best.mat');layout=[];
 for j=1:numel(old.layout)
    if part>0 && part~=j,continue,end
    lt=old.layout(j);
    if part==-1
       d=load(sprintf('%s_line_%d.mat',mode,j),'line');d=d.line;
    else
       d=one(lt.points,lt.x,lt.G);
    end
    layout=[layout d]; %#ok<AGROW>
    if part>0
       line=d;save(sprintf('%s_line_%d.mat',mode,j),'line','-v7');
       if strcmp(mode,'verify')
          src=load(sprintf('dense_line_%d.mat',j));assert(isequaln(src.line,line));
       end
       checkpoint(sprintf('%s line %d, active %d/%d, %.1f seconds elapsed',mode,j,nnz(d.ok),n,toc(tm)));return
    end
    if strcmp(mode,'dense') && part==0
       line=d;save(sprintf('line_%d.mat',j),'line');
    elseif strcmp(mode,'verify') && part==0
       source=load(sprintf('line_%d.mat',j));assert(isequaln(d,source.line));
    end
    checkpoint(sprintf('%s line %d, active %d/%d, %.1f seconds elapsed',mode,j,nnz(d.ok),n,toc(tm)));
 end
 m=grade(layout);t.rail_E=m.tau(:,1);t.rail_B=m.tau(:,2);t.all_active=m.live;t.met=m.hit;
 if strcmp(mode,'verify')
    prev=load('rail_dense.mat');assert(isequaln(prev.t,t)&&isequaln(prev.m,m));checkpoint('Rail fresh repeat exact.');
 else
    save(['rail_' mode '.mat'],'t','m','layout','-v7');writetable(t,['rail_' mode '.csv']);
    info=rmfield(m,{'tau','live','hit'}); info.row=old.row;
    info.mounts=rmfield(layout,{'tau','ok','F','L','strain','caps'});
    fid=fopen(['rail_' mode '.json'],'w');fprintf(fid,'%s',jsonencode(info,'PrettyPrint',true));fclose(fid);
 end
 checkpoint(sprintf('Rail %s: active %.4f both %.4f gap %.3f overlap %.3f margins %s',mode,m.active,m.met,m.gap*1000,m.overlap*1000,mat2str(m.margin,5)));
end
function d=one(pts,x,G)
  cc=cases{G};cc.seed.nBPA=1;dc=fr_unpackX(cc,x);cc.passes{1}.T1=@(~,q)q.T;cc.passes{1}.T2=@(~,~)eye(4);
  arg=qg;arg.resolvedRoute=struct('points',pts,'frames',{frames});[me,meta]=fr_mechBuild(C,cc,dc,kin,'compliant',arg);
  w=me.cell.Torque_ins(:,:,1,1);F=me.Ftendon(:);st=me.strain_p(:);L=me.cell.MuscleLength(:,1);
  ok=isfinite(F)&F>1e-6&~me.PulleySlack(:)&~me.PulleyInfeasible(:)&st>=0&st<=.24&all(isfinite(w),2);
  tau=[sum(w.*aE,2) sum(w.*aB,2)];tau(~ok,:)=0;
  meta.qg.qList=actual;caps=fr_sleevePrimitives(C,cc,dc,kin,me,meta);
  ob=fr_obstacles(C,cc,pts,frames,kin,actual,{},caps);
  d=struct('points',pts,'x',x,'G',G,'tau',tau,'ok',ok,'F',F,'strain',st,'L',L,'caps',{caps},'gap',ob.boneMargin,'fit',min(L-.016-me.sleeveLength_m(:)),'rest',dc.L0,'tendon',dc.tendon,'maxdiam_mm',max(fr_diameter(C,'20',st)));
end
function m=grade(lines)
   tau=zeros(n,2);live=true(n,1);caps=cell(1,n);
   for ii=1:numel(lines)
     z=lines(ii);tau=tau+z.tau;live=live&z.ok;
     for jj=1:n,w=z.caps{jj};w.branch=ii;caps{jj}=[caps{jj} w];end
   end
   hit=live&all(tau.*sign(H)>=abs(H)-1e-6,2);
   m=struct('active',mean(live),'met',mean(hit),'gap',min([lines.gap]),'overlap',fr_bundlePenetration(caps),'fit',min([lines.fit]),'margin',min(tau.*sign(H)-abs(H)),'tau',tau,'live',live,'hit',hit);
end
end
