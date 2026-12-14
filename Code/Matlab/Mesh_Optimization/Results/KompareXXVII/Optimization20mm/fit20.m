function fit20(home,C,t,mode,queue)
% Final search and independent replay. Keep the first pass as a separate record.
k=fileparts(home); site=char(t.site); n=4*t.nBPA; isBack=strcmp(site,'ercspn_r');
stem=fullfile(home,[site '_optimized']);rng(18000+t.actuator_id,'twister');
trim=strcmp(mode,'trim') || (strcmp(mode,'replay') && ismember(string(site),["ercspn_r","vas_int_r"]));
polish=strcmp(mode,'polish') || trim;
target=strcmp(mode,'target') || polish;
routed=strcmp(mode,'routing') || (ismember(string(mode),["replay","target","polish","trim"]) && ~ismember(string(site),["ercspn_r","soleus_r","med_gas_r"]));
if routed
    previous=load([stem '.mat']);stem=fullfile(home,[site '_routed']);rng(19000+t.actuator_id,'twister');
end
if target
    pre=load([stem '.mat']);stem=fullfile(home,[site '_target']);rng(22000+t.actuator_id,'twister');
end
if polish
    prior=load([stem '.mat']);stem=fullfile(home,[site '_polish']);rng(25000+t.actuator_id,'twister');
end
if trim
    origin=load([stem '.mat']);stem=fullfile(home,[site '_trim']);
end
if ~strcmp(mode,'replay') && isfile([stem '.mat']),return;end
a=load(fullfile(home,[site '.mat'])); cap=450; radius=.025;
if a.best.hits<a.best.loaded, radius=.05;end
if isBack
    cap=150;kin=fr_kinematics(C.osimStock);
    for gi=1:3
        z=load(fullfile(k,'Slide57','erector_rerun',sprintf('erector_n4_g%d_compliant.mat',gi)),'cs');
        cases{gi}=fr_densePilotCase(C,kin,z.cs);
    end
    c=cases{1}; P=c.seedLoc; H=c.target.tau(:);D=true(size(H));W=ones(size(H));W([1 end])=.5;
    assert(isequal(P,[-.14 .0439 .0436;-.055 .11 .0241]) && c.seed.nBPA==4 && c.diaNum==20);
    pass=c.passes{1};h=1e-6;
    for i=1:numel(D)
        q=pass.qStructs{i}; qp=q;qm=q; qp.(pass.sweptCoord)=q.(pass.sweptCoord)+h;qm.(pass.sweptCoord)=q.(pass.sweptCoord)-h;
        Tp(:,:,i)=fr_chainT(kin,qp,'torso','pelvis'); Tm(:,:,i)=fr_chainT(kin,qm,'torso','pelvis');
    end
    baseArm=lumbarArm(P);
else
    s=load(t.mat_file);o=s.g.obj;P=o.Location;D=logical(s.dom);H=s.tauHuman;
    w=[.5 1 1 1 .5]';W=(w*w').*D;slot=s.surveyMeta.slot;ax=s.spec.kin.axes(slot,:);ax=ax/norm(ax);
    assert(max(abs(reshape(sum(o.Torque_ins(:,:,:,slot).*reshape(ax,1,3,1),2),size(D))-s.g.tauB),[],'all','omitnan')<1e-8);
    % Affine map of each point into the primary child at each joint pose.
    np=size(P,1);M=zeros(3,4,np,numel(D));exitRow=o.PulleyExitIndex(slot);endRow=np;
    crossings=o.Cross;
    if routed
        % bipedal_kinematics_bi_hip.m uses both vastus guides on the femur.
        if strcmp(site,'vas_int_r'),crossings=[4 5];end
        endRow=crossings(slot);exitRow=endRow-1;
    end
    for u=1:numel(D)
        [ii,jj]=ind2sub(size(D),u);
        for j=1:np
            f=1+(j>=crossings(1))+(j>=crossings(2));M(:,4,j,u)=o.mapVectorToFrame([0 0 0],slot+1,ii,jj,f)';
            for b=1:3
                e=zeros(1,3);e(b)=1;M(:,b,j,u)=o.mapDirToFrame(e,slot+1,ii,jj,f)';
            end
        end
    end
    [baseArm,baseLen]=geometry(P);
    if isequal(crossings,o.Cross),assert(max(abs(o.MuscleLength-baseLen),[],'all')<1e-8);end
end
W=W/sum(W(:));avg=@(v)sum(W(D).*v(D));use=@(v)avg(sign(H).*v);
ref=use(baseArm);den=max(avg(abs(H)),1e-8);best=[];
if target
    if isBack,cap=300;else,cap=500;radius=.085;end
end
if polish,cap=120;end
if trim,cap=32;end
if strcmp(mode,'replay')
    old=load([stem '.mat']); [r,model]=assess(old.best.x,old.best.G);
    assert(isequaln(r,old.best),'Fresh replay of numeric results differs.');
    assert(r.count==n && r.diameter_mm==20 && r.loaded==nnz(D) && r.violation==0);
    if isBack
        cc=cases{r.G};frozen=fr_unpackX(cc,r.x);cc.movable=cc.movable([]);cc.seedLoc=P;
        [fixedTau,fixedActive,fixed]=fr_primaryRoutingSweep(C,kin,cc,frozen,'compliant');
        fixedF=fixed.segTension(:,cc.primaryCrossing);
        fixedArm=1000*fixedTau./max(eps,fixedF);
    else
        x=r.x;x(1:end-2)=0;f=assess(x,r.G);
        fixedActive=f.active;fixedArm=f.arm_mm;fixedTau=f.torque_Nm;
    end
    r.fixed_loaded=nnz(fixedActive & D);r.fixed_hits=nnz(fixedActive & D & fixedTau.*sign(H)>=abs(H)-1e-6);
    r.fixed_angle_arm_mm=fixedArm;r.fixed_angle_torque_Nm=fixedTau;
    r.replay_exact=true;r.evals=old.it;r.first_evals=a.it;r.seconds=old.elapsed+a.elapsed;
    if routed,r.evals=r.evals+previous.it;r.seconds=r.seconds+previous.elapsed;end
    if target,r.evals=r.evals+pre.it;r.seconds=r.seconds+pre.elapsed;end
    if polish,r.evals=r.evals+prior.it;r.seconds=r.seconds+prior.elapsed;end
    if trim,r.evals=r.evals+origin.it;r.seconds=r.seconds+origin.elapsed;end
    r.cross=model.Cross;r.tackle=model.TackleLineParts;r.kSpr=model.kSpr;
    r.reference_output_m=model.MuscleLength;
    r.reference_input_m=r.reference_output_m+(1-1/r.G)*model.deltaL(:,:,model.ActiveCrossing);
    r.origin_direction=model.Funit;
    r.mechanism='survey insertion';
    if routed,r.mechanism='routed segment';end
    if isBack,r.mechanism='OpenSim lumbar extension';end
    r.max_shift_mm=max(vecnorm(r.points_m-P,2,2))*1000;
    r.fmax_N=maxBPAforce(r.L0,'20');r.first_trial_of_best=old.at;
    r.source=char(t.mat_file);
    if isBack,r.source=C.osimStock;end
    % Numeric arrays are retained separately from the live MATLAB model.
    result=r;save([stem '_verified.mat'],'result','model','-v7');
    fp=fopen([stem '_verified.json'],'w');fprintf(fp,'%s\n',jsonencode(r,'PrettyPrint',true));fclose(fp);
    msg=sprintf('%s exact replay, %d/%d met, %d/%d in tension, geometric arm %.3f to %.3f mm.',site,r.hits,nnz(D),r.loaded,nnz(D),ref,r.geom_arm_mm);
    fp=fopen(fullfile(home,'CHECKPOINT.md'),'a');fprintf(fp,'- %s %s\n',char(datetime('now')),msg);fclose(fp);
    fprintf('%s\n',msg);return
end
send(queue,sprintf('%s refinement started. %d evaluations maximum.',site,cap));
histfile=[stem '_history.csv'];fp=fopen(histfile,'w');fprintf(fp,'trial,G,score,active,hits,coverage,shortfall,mean_arm_mm,geometry_arm_mm,violation,L0_m,tendon_m');fprintf(fp,',x%d',1:numel(a.best.x));fprintf(fp,'\n');fclose(fp);
tic0=tic; best=[];inc=cell(1,3);order=[1 2 3];if isBack,order=[2 1 3];end
if trim
    best=origin.best; at=0;
end
if isBack
    history=readmatrix(fullfile(home,[site '_history.csv']));
    clean=history(history(:,9)==0 & history(:,4)==numel(D),:);
    clean=sortrows(clean,[-5 7]); 
end
for it=1:cap
    g=order(mod(it-1,3)+1);
    if trim
        src=origin.best;x=src.x;g=src.G;
        if isBack
            cc=cases{g};
            if it<=4
                x(8)=max(cc.lb(8),x(8)-.002*it);
            else
                d=[1 0;-1 0;0 1;0 -1;1 1;1 -1;-1 1;-1 -1];
                x([3 6])=x([3 6])+d(mod(it-5,8)+1,:)'*.06*2^floor((it-5)/8);
            end
            x=max(cc.lb(:),min(cc.ub(:),x));
            pp=fr_locForPass(C,cc,fr_unpackX(cc,x),kin,1);
            span=@(p)max(vecnorm(pagemtimes(Tp(1:3,:,:),[p(2,:) 1]')-reshape(p(1,:),3,1,1),2,1),[],'all');
            x(7)=min(cc.ub(7),max(cc.lb(7),src.x(7)+src.x(8)-x(8)+10*(span(pp)-span(src.points_m))+.00006));
        else
            dp=reshape(x(1:end-2),size(P));[~,oldL]=geometry(P+dp);
            dirs=[1 0;-1 0;0 1;0 -1;1 1;1 -1;-1 1;-1 -1];d=dirs(mod(it-1,8)+1,:);
            for j=3:4
                q=dp(j,1:2);phi=d(j-2)*.009*ceil(it/8);
                dp(j,1:2)=q*[cos(phi) sin(phi);-sin(phi) cos(phi)];
            end
            dp(5,:)=dp(4,:);[~,newL]=geometry(P+dp);
            x(1:end-2)=dp(:);x(end-1)=x(end-1)+max(newL(:))-max(oldL(:))-.0002;
        end
    elseif polish
        if it==1,src=prior.best;else,src=best;end
        x=src.x;g=src.G;
        if it>=2 && isBack
            cc=cases{g};shrink=.25^(it/cap);
            if it<=9
                x(7)=prior.best.x(7)-.002*double(it-1);
            elseif mod(it,4)==0
                x(8)=x(8)-.001*shrink*rand;x(7)=x(7)-.0008*shrink*rand;
            else
                step=randn(9,1).*[.022;.024;1;.025;.025;1;0;0;0]*shrink;
                step(1:6)=step(1:6).*(rand(6,1)<.65);
                x=max(cc.lb(:),min(cc.ub(:),x+step));pp=fr_locForPass(C,cc,fr_unpackX(cc,x),kin,1);
                span=@(p)max(vecnorm(pagemtimes(Tp(1:3,:,:),[p(2,:) 1]')-reshape(p(1,:),3,1,1),2,1),[],'all');
                x(8)=max(cc.lb(8),min(cc.ub(8),x(8)+.004*shrink*randn));
                x(7)=x(7)+src.x(8)-x(8)+10*(span(pp)-span(src.points_m))+.002*shrink*randn;
            end
            x=max(cc.lb(:),min(cc.ub(:),x));
        elseif it>=2
            if it<=11
                x(end-1)=prior.best.x(end-1)-.0005*(it-1);
            else
                dp=reshape(x(1:end-2),size(P));[~,oldL]=geometry(P+dp);
                dp(3:4,:)=dp(3:4,:)+.0018*randn(2,3);
                dp=dp./max(1,vecnorm(dp,2,2)/radius);dp(5,:)=dp(4,:);
                [~,newL]=geometry(P+dp);x(1:end-2)=dp(:);
                x(end-1)=x(end-1)+max(newL(:))-max(oldL(:))+.0003*randn;
            end
        end
    elseif target && isBack
        g=1;cc=cases{1};source=pre.best;
        if ~isempty(best) && best.G==1 && best.violation==0 && best.loaded==nnz(D) && mod(it,4)~=0,source=best;end
        x=source.x;
        if it==1
            g=2;x=pre.inc{2}.x;
        else
            % Favor direct-drive layouts above the stock arm. Recenter BPA
            % length against the new maximum route while perturbing preload.
            factor=.27^(it/cap);
            pp=source.points_m;
            for nt=1:12
                dx=randn(9,1).*[.10;.11;2.8;.12;.12;3;0;0;0]*factor;
                if mod(it,7)==0,dx=dx*2;end
                x=max(cc.lb(:),min(cc.ub(:),source.x+dx));
                pp=fr_locForPass(C,cc,fr_unpackX(cc,x),kin,1);
                if use(lumbarArm(pp))>ref+.12,break;end
            end
            span=@(p)max(vecnorm(pagemtimes(Tp(1:3,:,:),[p(2,:) 1]')-reshape(p(1,:),3,1,1),2,1),[],'all');
            x(8)=max(cc.lb(8),min(cc.ub(8),x(8)+randn*.013*factor));
            x(7)=min(cc.ub(7),max(cc.lb(7),source.x(7)+source.x(8)-x(8)+ ...
                10*(span(pp)-span(source.points_m))+.008*randn*factor));
        end
    elseif target && it<=3
        x=pre.inc{g}.x;
    elseif ~target && routed && it<=21
        x=previous.inc{g}.x;
        if it>3
            x(1:end-2)=0;x(end)=.025;offsets=[-.008 .002 -.018 -.035 -.05 .01];
            x(end-1)=max(.05,max(baseLen(:))-.055-x(end)+offsets(ceil((it-3)/3)));
        elseif strcmp(site,'vas_int_r')
            [~,len0]=geometry(P+reshape(x(1:end-2),size(P)));
            x(end-1)=max(len0(:))-.055-x(end)-.006;
        end
    elseif it<=3
        x=a.incumbent{g}.x;
    elseif isBack && it<=9 && it-3<=size(clean,1)
        row=clean(it-3,:);x=row(12:end)';g=row(2);
    else
        if mod(it,4)~=0,g=best.G;end
        anchor=inc{g};
        if isBack && mod(it,5)==0
            row=clean(1,:);g=row(2);anchor.x=row(12:end)';
        end
        x=anchor.x;
        decay=.08^(it/cap);
        if isBack
            cc=cases{g};dx=randn(size(x)).*[.18;.18;4;.18;.18;4;.06;.035;0]*decay;
            mask=rand(size(x))<.38;mask(randi(8))=true;
            if mod(it,3)==0,mask(:)=false;mask(randi([7 8]))=true;end
            dx=dx.*mask;
            if mod(it,6)==1,dx(8)=-dx(7);end
            x=max(cc.lb(:),min(cc.ub(:),x+dx));
        else
            dp=reshape(x(1:end-2),size(P));[~,oldL]=geometry(P+dp);
            if mod(it,5)~=1
                % Bias the variation toward the two points defining the lever.
                ntry=1+6*(mod(it,3)==0);winner=-Inf;
                for m=1:ntry
                    step=randn(size(dp))*(.020*decay);
                    if mod(it,4)~=2,step(setdiff(1:np,[exitRow endRow]),:)=0;end
                    if mod(it,7)==0,step=randn(size(dp))*.030;end
                    cand=dp+step;cand=cand./max(1,vecnorm(cand,2,2)/radius);
                    if strcmp(site,'vas_int_r'),cand(end,:)=cand(end-1,:);end % rigid duplicate row
                    [ar,len]=geometry(P+cand);
                    merit=use(ar)+.4*min(ar(D).*sign(H(D)));
                    if merit>winner,winner=merit;dp2=cand;newL=len;end
                end
                dp=dp2;
            else
                newL=oldL;
            end
            if strcmp(site,'vas_int_r'),dp(end-1,:)=dp(end,:);[~,newL]=geometry(P+dp);end
            delta=max(newL(:))-max(oldL(:));dt=.008*randn*decay;
            if mod(it,8)==0,dt=0;end
            tendon=max(.02,min(.17,x(end)+dt));
            rest=x(end-1)+delta+x(end)-tendon+.0035*randn*decay;
            if mod(it,11)==0,rest=max(newL(:))-.055-tendon-.018*rand;end
            x=[dp(:);max(.05,min(1.3,rest));tendon];
        end
    end
    if strcmp(site,'vas_int_r'),qdp=reshape(x(1:end-2),size(P));qdp(end-1,:)=qdp(end,:);x(1:end-2)=qdp(:);end
    v=assess(x,g);
    fp=fopen(histfile,'a');fprintf(fp,'%d,%d,%.16g,%d,%d,%.10g,%.10g,%.10g,%.10g,%.12g,%.12g,%.12g',it,g,v.score,v.loaded,v.hits,v.coverage,v.deficit,v.mean_arm_mm,v.geom_arm_mm,v.violation,v.L0,v.tendon);fprintf(fp,',%.17g',x);fprintf(fp,'\n');fclose(fp);
    if isempty(inc{g})||v.score<inc{g}.score,inc{g}=v;end
    if (isempty(best)||v.score<best.score) && (~trim || (v.hits==nnz(D) && v.violation==0 && v.geom_arm_mm>ref+.1))
        best=v;at=it;save([stem '_partial.mat'],'best','at','it');
    end
    if mod(it,50)==0,send(queue,sprintf('%s %s trial %d, %d/%d reached.',site,mode,it,best.hits,nnz(D)));end
    if (it>=12 || polish) && best.hits==nnz(D) && best.violation==0 && best.geom_arm_mm>ref+.1,break;end
end
elapsed=toc(tic0);save([stem '.mat'],'best','inc','elapsed','it','at');
send(queue,sprintf('%s refinement saved. %d trials, %.1f s, %d/%d reached.',site,it,elapsed,best.hits,nnz(D)));
function [v,model]=assess(vec,ratio)
    v=struct('site',site,'x',vec,'count',n,'G',ratio,'diameter_mm',20,'start_points_m',P);
    if isBack
        cs=cases{ratio};des=fr_unpackX(cs,vec);
        [J,ok,mech]=fr_primaryRoutingSweep(C,kin,cs,des,'compliant');model=mech.cell;
        % A candidate rejected here cannot beat a complete, feasible incumbent.
        % Only a full constraint evaluation can qualify a design.
        skip=ismember(string(mode),["target","polish","trim"]) && ~isempty(best) && best.violation==0 && ...
            (any(~ok) || use(lumbarArm(mech.loc))<=ref+.10 || ...
             nnz(ok & J.*sign(H)>=abs(H)-1e-6)+1<best.hits);
        if skip
            rp=struct('violation',1e3,'cinfo',[]);
        else
            [~,rp]=fr_objective(C,cs,kin,vec,'compliant',struct('quiet',true,'envelopes',{{}}));
        end
        ft=mech.segTension(:,cs.primaryCrossing);A=1000*J./max(eps,ft);
        v.points_m=mech.loc;v.frames=mech.rowBodies;v.angles_deg=rad2deg(cs.passes{1}.th1);
        v.L0=des.L0;v.tendon=des.tendon;v.violation=rp.violation;v.constraints=rp.cinfo;
        geom=lumbarArm(v.points_m);strain=mech.strain_p;v.primary_crossing=cs.primaryCrossing;
        assert(mech.forceCopies==n && all(strcmp(v.frames(:),{'pelvis';'torso'})));
    else
        v.points_m=P+reshape(vec(1:end-2),size(P));v.L0=vec(end-1);v.tendon=vec(end);
        cfg=s.spec.pulley;cfg.nPulleyBPA=[n n];cfg.tackleLineParts=[ratio 1];cfg.gain=[ratio 1];
        if routed,cfg.pulleyExitIndex=crossings-1;end
        model=BiPam_pulley2_20261022(o.Name,v.points_m,crossings,20,o.TransformationMat,v.L0,v.L0*.76,v.tendon,o.FittingLength,o.Pressure,o.Xi0,o.Xi1,o.Xi2,o.Wraps,cfg);
        J=reshape(sum(model.Torque_ins(:,:,:,slot).*reshape(ax,1,3,1),2),size(D));
        A=1000*reshape(sum(cross(model.mA_ins(:,:,:,slot),model.u_t(:,:,:,slot),2).*reshape(ax,1,3,1),2),size(D));
        if routed
            % Downstream guides on the same segment have cancelling internal
            % line forces. Project the wrench at the first child-side guide.
            v.end_only_Nm=J;
            A=1000*reshape(sum(cross(model.mA_p(:,:,:,slot),model.uD_p(:,:,:,slot),2).*reshape(ax,1,3,1),2),size(D));
            J=A.*reshape(model.segTension(:,slot),size(D))/1000;
            v.displacement_check_m=max(abs(model.MuscleLength-geomLength(v.points_m)),[],'all');
            assert(v.displacement_check_m<1e-8);
        end
        ft=reshape(model.segTension(:,slot),size(D));strain=model.sContraction/v.L0;
        ok=~model.PulleySlack & ~model.PulleyInfeasible & ft>1e-6 & isfinite(J) & strain>=-1e-9 & strain<=.24+1e-9;
        v.violation=0;geom=geometry(v.points_m);v.primary_crossing=slot;
    end
    J(~ok)=0;A(~isfinite(A))=0;v.active=ok;v.domain=D;v.target_Nm=H;v.torque_Nm=J;v.arm_mm=A;v.force_N=ft;v.strain=strain;
    v.start_geom_mm=baseArm;v.geometry_mm=geom;v.ref_arm_mm=ref;v.geom_arm_mm=use(geom);v.mean_arm_mm=use(A);
    v.pressure=model.Pressure;v.Xi0=model.Xi0;v.Xi1=model.Xi1;v.Xi2=model.Xi2;v.kmax=model.Kmax;v.fitting=model.FittingLength;v.wraps=model.Wraps;
    v.loaded=nnz(ok&D);hit=ok & J.*sign(H)>=abs(H)-1e-6;v.hits=nnz(hit & D);v.coverage=avg(hit);
    shortage=max(0,abs(H)-J.*sign(H));v.deficit=avg(shortage)/den;v.worst_Nm=max(shortage(D));v.positive=nnz(D & J.*sign(H)>0);
    v.score=1e4*(v.loaded<nnz(D))+1e4*(v.violation>0)+100*v.violation+500*(1-avg(ok))+ ...
        26*(1-v.coverage)+.22*(nnz(D)-v.hits)+4*v.deficit+v.worst_Nm/den-0.012*v.geom_arm_mm+ ...
        3*(v.geom_arm_mm<=ref+.1)+.01*max(0,ref-v.geom_arm_mm);
    if target && v.geom_arm_mm<=ref+.1,v.score=v.score+1000;end
    if polish && v.loaded==nnz(D) && v.violation==0 && v.geom_arm_mm>ref+.1
        v.score=100*(nnz(D)-v.hits)+v.worst_Nm+v.deficit;
    end
    if ~isfinite(v.score),v.score=1e9;end
end
function len=geomLength(pts)
    [~,len]=geometry(pts);
end
function [ar,len]=geometry(pts)
    world=reshape(sum(M.*reshape([pts ones(np,1)]',1,4,np,1),2),3,np,[]);
    len=reshape(sum(vecnorm(diff(world,1,2),2,1),2),size(D));
    diffPt=world(:,exitRow,:)-world(:,endRow,:);
    ar=reshape(1000*sum(cross(world(:,endRow,:),diffPt./vecnorm(diffPt,2,1),1).*ax(:),1),size(D));
end
function ar=lumbarArm(pts)
    v1=reshape(pts(1,:),3,1,1);v2=[pts(2,:) 1]';
    plus=vecnorm(pagemtimes(Tp(1:3,:,:),v2)-v1,2,1);
    minus=vecnorm(pagemtimes(Tm(1:3,:,:),v2)-v1,2,1);
    ar=reshape(1000*(minus-plus)/(2*h),[],1);
end
end
