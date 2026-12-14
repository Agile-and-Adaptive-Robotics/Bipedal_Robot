function run20(mode,site)
% Run search, refine, routing, target, polish, trim, then replay in separate MATLAB processes.
if nargin<1, mode='search'; end
home=fileparts(mfilename('fullpath')); k=fileparts(home); mo=fileparts(fileparts(k));
go=fullfile(home,'inputs.csv');
T=readtable(go,'TextType','string'); assert(height(T)==8);
assert(all(T.diameter_saved_mm==40));
if nargin>1,T=T(T.site==string(site),:);assert(height(T)==1);end
assert(ismember(string(mode),["search","refine","routing","target","polish","trim","replay"]));
if strcmp(mode,'routing')
    T=T(~ismember(T.site,["ercspn_r","soleus_r","med_gas_r"]),:);
elseif ismember(string(mode),["target","polish","trim"])
    T=T(ismember(T.site,["ercspn_r","vas_int_r"]),:);
end
n=min(height(T),feature('numcores')); tic;
if ismember(string(mode),["search","refine","routing","target","polish","trim"])
    fprintf('Starting %d workers\n',n);
    pc=parcluster('local');
    tmp=fullfile(tempdir,['kompare20_workers_' mode]);if ~isfolder(tmp),mkdir(tmp);end
    pc.JobStorageLocation=tmp;
    pool=parpool(pc,min(pc.NumWorkers,n),'AutoAddClientPath',true);
    rehash
    D=parallel.pool.DataQueue;afterEach(D,@entry);
    parfor i=1:height(T)
        one(home,mo,T(i,:),mode,D);
    end
    delete(pool)
else
    for i=1:height(T)
        one(home,mo,T(i,:),mode,[]);
    end
end
fprintf('Total seconds %.2f\n',toc)
function entry(s)
    fprintf('%s\n',s);
    fp=fopen(fullfile(home,'CHECKPOINT.md'),'a');
    fprintf(fp,'- %s %s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')),s);fclose(fp);
end
end
function one(home,mo,t,mode,queue)
addpath(fullfile(mo,'Functional_Routing_20261027','campaign_20261103'));
addpath(home);rehash;
try
    C=fr_setup();
    if ismember(string(mode),["refine","replay","routing","target","polish","trim"])
        fit20(home,C,t,mode,queue);
    else
        search20(home,C,t,mode,queue);
    end
catch ex
    message=getReport(ex,'extended','hyperlinks','off');
    file=fullfile(home,char(t.site+"_"+mode+"_error.txt"));
    fid=fopen(file,'w');fprintf(fid,'%s\n',message);fclose(fid);
    fprintf('ERROR %s\n',message);
    if ~isempty(queue),send(queue,sprintf('%s stopped. See %s.',t.site,file));end
    rethrow(ex)
end
end
