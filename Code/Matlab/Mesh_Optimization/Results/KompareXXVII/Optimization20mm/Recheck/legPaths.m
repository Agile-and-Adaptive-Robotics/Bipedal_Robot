function K=legPaths(kind,X,S,ref,cam,C,full)
% Sagittal design. CAD positions use the right thigh at the hip as origin.
% Both q and ankle are in OpenSim signs. Positive ankle points toward +Z.
K=struct(); Q=S.q(:); n=numel(Q); mid=Q==0;
R=S.robot; R(3,4,:)=0;
if strcmp(kind,'cam')
  ctx=cam.ctxCamBest; old=ctx;pr=cam.predBest;
  % Match the cam's tibial datum to the CAD shank pin at home. The entire
  % contour remains in its native design plane. Use CAD motion thereafter.
  [~,iz]=min(abs(ctx.phiD)); offset=S.robot(1:3,4,end)-ctx.T_f_t1(1:3,4,iz);
  offset(3)=0;K.offset=offset;
  stride=2;if ~full,stride=4;end
  ids=1:stride:numel(Q); q=Q(ids);n=numel(q);
  ctx.N=n;ctx.phiD=q;ctx.phi=deg2rad(q);ctx.idxMaxFlex=1;
  fields={'T_f_t1','T_t1_f','T_ICR_t1','T_t1_ICR','T_Pam','T_Pam_inv'};
  for k=1:numel(fields),ctx.(fields{k})=zeros(4,4,n);end
  for k=1:n
     j=ids(k);tp=R(:,:,j);tp(1:3,4)=tp(1:3,4)-offset;
     % Composition used by the contact solver, t1 -> ICR -> femur.
     v=interp1(old.phiD(:),reshape(old.T_t1_ICR(1:3,4,:),3,[])',q(k),'linear','extrap')';
     ti=[eye(3),v;0 0 0 1];
     ctx.T_t1_ICR(:,:,k)=ti;ctx.T_ICR_t1(:,:,k)=inv(ti);
     ctx.T_f_t1(:,:,k)=tp;ctx.T_t1_f(:,:,k)=inv(tp);
     ctx.T_Pam(:,:,k)=tp*ti;ctx.T_Pam_inv(:,:,k)=inv(tp*ti);
  end
  origin=[X(1:2),0]-offset';tip=pr.pEnd(:)';tip(1:2)=tip(1:2)+X(3:4);
  [loc,~,info]=buildDistalRingLocation20mm(origin,tip,pr.tendon,ctx);
  guide=info.seed20(2,:);bay=norm(guide-origin);
  L=zeros(n,1);K.P=cell(n,1);K.active=info.active;
  for k=1:n
    P=loc(:,:,k);P(6:9,:)=(ctx.T_Pam(1:3,:,k)*[P(6:9,:) ones(4,1)]')';
    active=logical(info.active(:,k));active(1:2)=false;active(9)=true;
    % Loaded entry stays fixed on the femur, following fr_screenVastiCamBranches.
    path=[origin;guide;P(active,:)];
    K.P{k}=path+offset';L(k)=sum(vecnorm(diff(path),2,2));
  end
  T=jsondecode(fileread(fullfile(C.camp,'run_20261106_remaining20','targets','vasti_individual.json')));
  K.H=interp1(T.vas_int_r.knee_deg,T.vas_int_r.target_Nm,q,'pchip');
  K.arm=-gradient(L)./gradient(deg2rad(q));K.q=q;K.a=zeros(size(q));K.length=L;
  K.bay=bay;K.p0=origin+offset';K.p1=guide+offset';K.fit=ctx.fitting;K.Xi=C.Xi.Xi0_ext;
  K.tangent_points=[sum(info.active(3:8,:),1)]';K.fitWarning=any(info.femurOverflow(:)|info.femurCrossingCollision(:));
elseif strcmp(kind,'semi')
  if full,tag='dense';else,tag='search';end
  H=jsondecode(fileread(fullfile(C.camp,'run_20261106_remaining20','targets',['semimem_' tag '.json'])));
  [h,q]=ndgrid(H.axis1_deg,H.axis2_deg);q=q(:);h=h(:);index=round(2*(q+120))+1;
  K.H=[H.target1_Nm(:) H.target2_Nm(:)];K.q=q;K.a=h;
  % Local to hip center, thigh, and shank. Two straight femoral bay guides.
  a=[X(1:2) -.0145];b=[X(3:4) -.033];d=[X(5:6) -.057];u=[X(7:8) -.05576];
  prox=[cosd(h)*a(1)+sind(h)*a(2),-sind(h)*a(1)+cosd(h)*a(2),repmat(a(3),numel(h),1)];
  lh=vecnorm(prox-b,2,2);ah=-sum((prox-b).*[prox(:,2),-prox(:,1),zeros(size(h))],2)./lh;
  end1=[.047 -.113 -.02776];end2=S.ankle(:)'+[.038 .048 .004];
  M=reshape(pagemtimes(S.robot(1:3,:,:),[u 1]'),3,[])';
  lk=vecnorm(M-d,2,2);ak=-gradient(lk)./gradient(deg2rad(Q));
  K.bay=norm(b-d);K.length=lh+K.bay+lk(index)+norm(u-end1)+norm(end1-end2);
  K.arm=[ah ak(index)];K.p0=b;K.p1=d;K.fit=.025;K.Xi=C.Xi.Xi0_flx;
  K.pelvis=a;K.shank=u;K.tail=[end1;end2];K.P=cell(numel(h),1);
  for i=1:numel(h)
     K.P{i}=[prox(i,:);b;d;(S.robot(1:3,:,index(i))*[[u;end1;end2] ones(3,1)]')'];
  end
  K.tangent_points=zeros(size(h));K.fitWarning=false;
else
  % Fixed femoral and shank guides, straight BPA between the shank
  % guides, heel contact expressed in the calcaneus frame at ankle neutral.
  % The two cable ends are on opposite ends of the active span.
  if full,tag='dense';else,tag='search';end
  H=jsondecode(fileread(fullfile(C.camp,'run_20261106_remaining20','targets',['med_gas_' tag '.json'])));
  [q,a]=ndgrid(H.axis1_deg,H.axis2_deg);q=q(:);a=a(:);index=round(2*(q+120))+1;
  K.H=[H.target1_Nm(:) H.target2_Nm(:)]; K.q=q;K.a=a;
  % Translate the seed near the joint by the home ICR displacement.
  di=(ref.CAD_icr_xy_mm-ref.gait_icr_xy_mm)'/1000;
  f=[-.030,-.402,-.026]+[di,0]+[X(1:2),0];
  b=[X(3),X(4),-.026];d=S.ankle(:)'+[X(5),X(6),-.026];
  foot=S.heel*[0;.031;-.005;1];foot=foot(1:3)'+[X(7:8),0];
  M=reshape(pagemtimes(S.robot(1:3,:,:),[b 1]'),3,[])';
  lk=vecnorm(M-f,2,2);ak=-gradient(lk)./gradient(deg2rad(Q));
  P=S.ankle(:)'+[cosd(a)*foot(1)-sind(a)*foot(2),sind(a)*foot(1)+cosd(a)*foot(2),repmat(foot(3),numel(a),1)];
  la=vecnorm(P-d,2,2);armA=-sum((P-d).*[S.ankle(2)-P(:,2),P(:,1)-S.ankle(1),zeros(size(a))],2)./la;
  K.bay=norm(b-d);K.length=lk(index)+K.bay+la;K.arm=[ak(index),armA];
  K.p0=b;K.p1=d;K.heel=foot;K.femur=f;K.fit=.025;K.Xi=C.Xi.Xi0_flx;K.fitWarning=false;
  K.P=cell(numel(a),1);
  for i=1:numel(a)
     K.P{i}=[f;(S.robot(1:3,:,index(i))*[[b;d;P(i,:)] ones(3,1)]')'];
  end
  K.tangent_points=zeros(size(a));
end
end

