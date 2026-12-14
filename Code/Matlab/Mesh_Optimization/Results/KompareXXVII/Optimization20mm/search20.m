function search20(home,C,t,mode,queue)
% Bounded multistart direct search. All coordinates in their own segment frame.
k=fileparts(home); site=char(t.site); stem=fullfile(home,site); count=4*t.nBPA;
lumbar=strcmp(site,'ercspn_r'); rng(1200+t.actuator_id,'twister');
if strcmp(mode,'search') && isfile([stem '.mat']),return;end
tic0=tic; cap=640; Gorder=unique([t.G_survey 1 2 3],'stable');
if lumbar
    cap=225; kin=fr_kinematics(C.osimStock); Gorder=[2 1 3];
    for g=Gorder
        z=load(fullfile(k,'Slide57','erector_rerun',sprintf('erector_n4_g%d_compliant.mat',g)));
        cs=z.cs; assert(cs.seed.nBPA==count && cs.diaNum==20 && cs.txConfig.gain(1)==g);
        assert(max(abs(cs.seedLoc-[-.14 .0439 .0436;-.055 .11 .0241]),[],'all')<1e-6)
        cases{g}=fr_densePilotCase(C,kin,cs);
        lo{g}=cs.lb(:);hi{g}=cs.ub(:);
        d=z.d; warm{g}=[cs.xSeed(:),[reshape(d.uv',[],1);d.L0*10;d.tendon*10;d.seriesSplit]];
    end
    H=cases{1}.target.tau(:);D=true(size(H));W=double(D);P=cs.seedLoc;
else
    s=load(t.mat_file); o=s.g.obj; P=o.Location; slot=s.surveyMeta.slot;
    ax=s.spec.kin.axes(slot,:); ax=reshape(ax/norm(ax),1,3,1);
    D=logical(s.dom); H=s.tauHuman; w=[.5 1 1 1 .5]'; W=(w*w').*D;
    assert(isequal(size(W),size(H)));
    L=o.RestingL; M=max(o.MuscleLength(:))-2*o.FittingLength-o.Xi0;
    Q=zeros(numel(P),1); Lb=[Q-.025;max(.05,.48*L);.02]; Ub=[Q+.025;max(1.8*L,M+.12);.17];
    for g=Gorder
        lo{g}=Lb;hi{g}=Ub;
        warm{g}=[Q;L;o.TendonL];
        for delta=[-.008 .001 -.025 .009 -.04 -.055 -.075 .02]
            warm{g}(:,end+1)=[Q;M+delta-.025;.025];
        end
    end
end
W=W/sum(W(:)); avg=@(v)sum(W(D).*v(D)); ref=0;
if strcmp(mode,'verify')
    a=load([stem '.mat']);ref=a.best.ref_arm_mm; v=evaluate(a.best.x,a.best.G);
    exact=isequaln(v,a.best);
    assert(exact,'Fresh-process result differs for %s',site);
    msg=sprintf('%s replay exact, %d/%d target cells, %d/%d active.',site,v.hits,nnz(D),v.loaded,nnz(D));
    fid=fopen(fullfile(home,'CHECKPOINT.md'),'a');fprintf(fid,'- %s %s\n',char(datetime('now')),msg);fclose(fid);
    fprintf('%s\n',msg);writejson([stem '_verified.json'],v);return
end
send(queue,sprintf('%s started, %d x 20 mm, first travel ratio %d.',site,count,Gorder(1)));
best=[]; score=inf(1,3); incumbent=cell(1,3); first=struct([]);
path=[stem '_history.csv']; fid=fopen(path,'w');fprintf(fid,'trial,G,score,active,hits,weighted_hit,shortfall,arm_mm,violation,L0_m,tendon_m');
fprintf(fid,',x%d',1:numel(lo{1}));fprintf(fid,'\n');fclose(fid);
for it=1:cap
    [~,ig]=min(score);g=Gorder(mod(it-1,3)+1); j=ceil(it/3);
    if j<=size(warm{g},2)
        x=warm{g}(:,j);
    else
        if it>cap*.27 && mod(it,5)~=0,g=ig;end
        x=incumbent{g}.x;
        step=(hi{g}-lo{g})*(.20*(.04^(it/cap)))*(.25+rand);
        if mod(it,9)==0,step=(hi{g}-lo{g})*.25;end
        ids=rand(size(x))<.4;ids(randi(numel(x)))=true;
        if mod(it,4)==1,ids(:)=false;ids(randi(numel(x)))=true;end
        dx=step.*randn(size(x)).*ids;
        if ~lumbar && mod(it,3)==1,dx(end-1)=-dx(end)+.002*randn;end
        x=x+dx;
    end
    x=max(lo{g},min(hi{g},x));
    if ~lumbar
        dp=reshape(x(1:end-2),size(P));dp=dp./max(1,vecnorm(dp,2,2)/.025);x(1:end-2)=dp(:);
    end
    v=evaluate(x,g);
    if it==1
        if lumbar,ref=v.mean_arm_mm;
        else,ref=avg(max(0,arm(o).*sign(H)));end
        if ~isfinite(ref),ref=0;end
        v=evaluate(x,g); first=v;
    end
    fid=fopen(path,'a'); fprintf(fid,'%d,%d,%.16g,%d,%d,%.10g,%.10g,%.10g,%.12g,%.12g,%.12g',it,g,v.score,v.loaded,v.hits,v.coverage,v.deficit,v.mean_arm_mm,v.violation,v.L0,v.tendon);fprintf(fid,',%.17g',x);fprintf(fid,'\n');fclose(fid);
    if isempty(incumbent{g}) || v.score<score(g),score(g)=v.score;incumbent{g}=v;end
    if isempty(best) || v.score<best.score
        best=v; at=it;
        save([stem '_partial.mat'],'best','first','at','it');
    end
    if mod(it,100)==0,send(queue,sprintf('%s trial %d, %d/%d cells reached.',site,it,best.hits,nnz(D)));end
    if it>=3*size(warm{g},2) && best.hits==nnz(D) && best.violation==0 && best.mean_arm_mm>ref+.01,break;end
end
elapsed=toc(tic0);
save([stem '_done.mat'],'best','first','at','it','elapsed','incumbent');
writejson([stem '.json'],best); movefile([stem '_done.mat'],[stem '.mat'],'f');
send(queue,sprintf('%s saved after %d trials (%.1f s), %d/%d active, %d/%d reached.',site,it,elapsed,best.loaded,nnz(D),best.hits,nnz(D)));
function a=arm(b)
    a=1000*reshape(sum(cross(b.mA_ins(:,:,:,slot),b.u_t(:,:,:,slot),2).*ax,2),size(D));
end
function r=evaluate(xg,ratio)
    r=struct('site',site,'count',count,'diameter_mm',20,'G',ratio,'x',xg,'ref_arm_mm',ref,'start_points_m',P);
    if lumbar
        c=cases{ratio}; design=fr_unpackX(c,xg);
        [~,rep]=fr_objective(C,c,kin,xg,'compliant',struct('quiet',true,'envelopes',{{}}));
        [J,active,m]=fr_primaryRoutingSweep(C,kin,c,design,'compliant');
        ft=m.segTension(:,c.primaryCrossing);A=1000*J./max(ft,eps);
        [r.points_m,r.frames]=fr_locForPass(C,c,design,kin,1);r.angles_deg=rad2deg(c.passes{1}.th1);
        r.L0=design.L0;r.tendon=design.tendon;r.violation=rep.violation;r.constraints=rep.cinfo;
    else
        r.points_m=P+reshape(xg(1:end-2),size(P));r.L0=xg(end-1);r.tendon=xg(end);
        cfg=s.spec.pulley; cfg.nPulleyBPA=[count count];cfg.tackleLineParts=[ratio 1];cfg.gain=[ratio 1];
        b=BiPam_pulley2_20261022(o.Name,r.points_m,o.Cross,20,o.TransformationMat,r.L0,.76*r.L0,r.tendon,o.FittingLength,o.Pressure,o.Xi0,o.Xi1,o.Xi2,o.Wraps,cfg);
        J=reshape(sum(b.Torque_ins(:,:,:,slot).*ax,2),size(D)); A=arm(b);ft=reshape(b.segTension(:,slot),size(D));
        active=~b.PulleySlack & ~b.PulleyInfeasible & isfinite(J) & ft>1e-6 & reshape(b.strain_p,size(D))<=.24+1e-9;
        r.violation=0;
    end
    J(~active)=0; A(~isfinite(A))=0;
    r.active=active;r.domain=D;r.target_Nm=H;r.torque_Nm=J;r.force_N=ft;r.arm_mm=A;
    r.mean_arm_mm=avg(max(0,A.*sign(H)));r.loaded=nnz(active & D);
    hit=active & J.*sign(H)>=abs(H)-1e-6;r.hits=nnz(hit & D);r.coverage=avg(hit);
    deficit=max(0,abs(H)-J.*sign(H)); scale=max(1e-6,avg(abs(H)));
    r.deficit=avg(deficit)/scale;
    r.score=1000*(r.loaded<nnz(D))+1000*(r.violation>0)+100*min(10,r.violation)+100*(1-avg(active))+10*(1-r.coverage)+3*r.deficit+max(deficit(D))/scale+.05*(nnz(D)-r.hits)-.008*r.mean_arm_mm+2*(r.mean_arm_mm<=ref+.01);
    if ~isfinite(r.score),r.score=1e8;end
end
end
function writejson(path,r)
fid=fopen(path,'w');fprintf(fid,'%s\n',jsonencode(r,'PrettyPrint',true));fclose(fid);
end
