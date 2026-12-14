function audit_lumbar()
here=fileparts(mfilename('fullpath'));base=fileparts(here);k=fileparts(base);
mo=fileparts(fileparts(k));addpath(fullfile(mo,'Functional_Routing_20261027','campaign_20261103'));
C=fr_setup();kin=fr_kinematics(C.osimStock);
z=load(fullfile(k,'Slide57','erector_rerun','erector_n4_g1_compliant.mat'),'cs');
s=load(fullfile(base,'ercspn_r_trim_verified.mat'),'result');
v=s.result;cs=z.cs;d=fr_unpackX(cs,v.x);
assert(v.replay_exact && v.count==4 && v.G==1 && v.diameter_mm==20);
assert(max(abs(fr_locForPass(C,cs,d,kin,1)-v.points_m),[],'all')<1e-11);
t=readtable(fullfile(here,'target_2d.csv'));
n=height(t);assert(all(t.R==0) && n==71*61);
T1=cs.passes{1}.T1;
% This joint rotates about a fixed origin, first Z then the rotated X.
% Cache the T matrices once. Compare them to the original implementation.
qs=cell(1,n);axisE=zeros(n,3);axisB=axisE;
for j=1:n
    e=t.E(j);b=t.B(j);
    rz=[cosd(e) -sind(e) 0;sind(e) cosd(e) 0;0 0 1];
    rx=[1 0 0;0 cosd(b) -sind(b);0 sind(b) cosd(b)];
    R=rz*rx;T=[R [-.1007;.0815;0];0 0 0 1];qs{j}=struct('T',T);
    axisE(j,:)=[0 0 1]*R;axisB(j,:)=[1 0 0]*rx;
    if mod(j-1,257)==0 || j==n
        q=kin.qDefault;q.lumbar_extension=deg2rad(e);q.lumbar_bending=deg2rad(b);
        assert(max(abs(T1(kin,q)-T),[],'all')<1e-9);
    end
end
cs.passes{1}.T1=@(~,q)q.T;
cs.passes{1}.T2=@(~,~)eye(4);
qg=struct('passIdx',1,'qList',{qs});tic
m=fr_mechBuild(C,cs,d,kin,'compliant',qg);c=m.cell;
assert(m.forceCopies==4 && abs(m.kmax-v.kmax)<1e-12 && c.Pressure==620);
L=c.MuscleLength;err=max(abs(L(:,1)-t.opt_L));assert(err<1e-9)
w=c.Torque_ins(:,:,1,1)*m.forceCopies;
t.tension_N=m.Ftendon*m.forceCopies;t.strain=m.strain_p;t.slack=m.PulleySlack;t.infeasible=m.PulleyInfeasible;
t.active=isfinite(t.tension_N) & t.tension_N>1e-6 & ~t.slack & ~t.infeasible & t.strain>=-1e-9 & t.strain<=.24+1e-9 & all(isfinite(w),2);
t.robot_E=sum(w.*axisE,2);t.robot_B=sum(w.*axisB,2);
t.robot_E(~t.active)=0;t.robot_B(~t.active)=0;
t.met_E=t.active & sign(t.human_E).*t.robot_E>=abs(t.human_E)-1e-6;
t.met_B=t.active & sign(t.human_B).*t.robot_B>=abs(t.human_B)-1e-6;
t.both=t.met_E & t.met_B;
writetable(t,fullfile(here,'lumbar_2d.csv'));save(fullfile(here,'lumbar_2d.mat'),'t','v','axisE','axisB');
fprintf('Grid %d, length error %.4g m, %.2f s\n',n,err,toc);
for step=[1 .5]
    use=mod(t.E,step)==0 & mod(t.B,step)==0;
    wt=(1-.5*ismember(t.E,[-20 15])).*(1-.5*ismember(t.B,[-15 15])).*use;
    pct=100*wt'*double([t.active t.met_E t.met_B t.both])/sum(wt);
    fprintf('%.1f degrees. Active %.5f, extension %.5f, bending %.5f, both %.5f percent.\n',step,pct);
end
id=find(ismember(t.E,[-20 15]) & t.B==0);
assert(max(abs(t.robot_E(id)-v.torque_Nm([1 end])))<1e-5)
fp=fopen(fullfile(here,'CHECKPOINT.md'),'a');fprintf(fp,'- Saved 4331 paired poses with signed torque, tension, and active flags. Verified lengths and extension endpoints.\n');fclose(fp);
end
