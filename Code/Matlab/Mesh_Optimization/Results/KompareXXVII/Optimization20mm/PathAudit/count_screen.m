function count_screen(verify)
if nargin<1,verify=false;end
% Keep route, material, load, G and both lengths fixed. Reuse archived counts.
here=fileparts(mfilename('fullpath'));base=fileparts(here);
mo=fileparts(fileparts(fileparts(base)));
addpath(fullfile(mo,'Functional_Routing_20261027','campaign_20261103'));fr_setup();
t=readtable(fullfile(base,'summary.csv'),'TextType','string');
f=fullfile(here,'leg_counts.csv');
if verify
    matches=readtable(f,'TextType','string');
    f=fullfile(here,'leg_check.csv');
end
fid=fopen(f,'w');fprintf(fid,'site,count,original_count,poses,active,hits,weighted_met_pct,worst_deficit_Nm\n');fclose(fid);
for j=2:height(t)
    [~,name,ext]=fileparts(t.result_file(j));v=load(fullfile(base,name+ext),'result');v=v.result;
    s=load(v.source,'spec','g');o=s.g.obj;
    sl=v.primary_crossing;ax=s.spec.kin.axes(sl,:);ax=reshape(ax/norm(ax),1,3,1);
    D=v.domain;H=v.target_Nm;w=[.5;1;1;1;.5];W=(w*w').*D;W=W/sum(W(:));
    div=1+4*strcmp(v.site,'vas_int_r');
    choices=1:12;
    if verify
        okrows=matches.site==string(v.site) & matches.hits==matches.poses;
        choices=setdiff(min(matches.count(okrows)),v.count);
    end
    for n=choices
        if n==v.count
            J=v.torque_Nm;ok=v.active;
        else
            cfg=s.spec.pulley;cfg.nPulleyBPA=[n n];cfg.tackleLineParts=v.tackle;cfg.gain=v.tackle;
            routed=strcmp(v.mechanism,'routed segment');
            if routed,cfg.pulleyExitIndex=v.cross-1;end
            b=BiPam_pulley2_20261022(o.Name,v.points_m,v.cross,20,o.TransformationMat,v.L0,v.kmax,v.tendon,v.fitting,v.pressure,v.Xi0,v.Xi1,v.Xi2,v.wraps,cfg);
            ft=reshape(b.segTension(:,sl),size(D));
            if routed
                J=ft.*reshape(sum(cross(b.mA_p(:,:,:,sl),b.uD_p(:,:,:,sl),2).*ax,2),size(D));
            else
                J=reshape(sum(b.Torque_ins(:,:,:,sl).*ax,2),size(D));
            end
            st=b.sContraction/v.L0;
            ok=~b.PulleySlack & ~b.PulleyInfeasible & ft>1e-6 & isfinite(J) & st>=-1e-9 & st<=.24+1e-9;
            J(~ok)=0;
        end
        hit=ok & J.*sign(H)>=abs(H)-1e-6;deficit=max(0,abs(H)-J.*sign(H));
        fid=fopen(f,'a');fprintf(fid,'%s,%d,%d,%d,%d,%d,%.12g,%.12g\n',v.site,n,v.count,nnz(D)/div,nnz(ok&D)/div,nnz(hit&D)/div,100*sum(W(hit)),max(deficit(D)));fclose(fid);
    end
    if ~verify
        fid=fopen(fullfile(here,'CHECKPOINT.md'),'a');fprintf(fid,'- %s counts 1 through 12 screened with fixed geometry and original reference row.\n',v.site);fclose(fid);
    end
end
if verify
    out=readtable(f,'TextType','string');
    assert(all(ismember(out,matches)) && height(out)==4)
    disp(out)
end
end
