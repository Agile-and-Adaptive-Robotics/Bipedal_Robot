function audit = plot_validation(kind, outputDir)
% Reproduce the dissertation validation plots from the saved plotted arrays.
% No identification, route optimization, or force-model rerun is performed.
arguments
    kind (1,1) string {mustBeMember(kind,["extensor","flexor"])}
    outputDir (1,1) string = ""
end
here = fileparts(mfilename('fullpath'));
chapter = fileparts(fileparts(here));
root = here;
while ~isfile(fullfile(root,'AGENTS.md'))
    parent=fileparts(root); assert(~strcmp(parent,root),'Repository root not found'); root=parent;
end
if outputDir == "", outputDir=string(chapter); end
if ~isfolder(outputDir), mkdir(outputDir); end
palette=fileread(fullfile(root,'Code','Matlab','Colors.m'));
colors=zeros(7,3);
for j=[5 6 7]
    token=regexp(palette,sprintf('c\\{%d\\} = ''#([0-9A-Fa-f]{6})''',j),'tokens','once');
    assert(~isempty(token),'Missing Colors.m palette entry');
    colors(j,:)=sscanf(token{1},'%2x%2x%2x',[1 3])/255;
end
data=jsondecode(fileread(fullfile(here,kind+'_data.json')));
% JSON series may have different optional fields, so select without concatenation.
design=pick(data.series,'design');human=pick(data.series,'human');measured=pick(data.series,'measured');
pressure=data.pressure_kPa(:);low=pressure<600;area=measured.area;
if isscalar(area),area=repmat(area,numel(pressure),1);else,area=area(:);end
assert(numel(pressure)==numel(measured.x));
assert(numel(design.x)==100 && numel(human.x)==100);
assert(sum(low)==9*(kind=="extensor")+10*(kind=="flexor"));
f=figure('Visible','off','Color','w','Units','points','Position',[20 20 422 338]);
cleanup=onCleanup(@()close(f));
ax=axes(f,'Units','points','Position',[46.5 39.125 372 293.25],...
    'FontName','Arial','FontWeight','bold','FontSize',12,'LineWidth',2,...
    'Box','off','TickDir','in','XMinorTick','on','YMinorTick','on');
hold(ax,'on');xlim(ax,[-125 15]);ylim(ax,data.ylim);
xticks(ax,-120:30:0);yticks(ax,ceil(data.ylim(1)/10)*10:10:data.ylim(2));
h1=plot(ax,design.x,design.y,'-','Color',colors(5,:),'LineWidth',2.5);
h2=plot(ax,human.x,human.y,':','Color','k','LineWidth',3);
handles=[h1 h2];labels={'Predicted, 620 kPa'};
if kind=="extensor",labels{2}='Vastus medialis target';else,labels{2}='Biceps femoris short-head target';end
if any(~low)
    h=scatter(ax,measured.x(~low),measured.y(~low),area(~low),'o','filled',...
        'MarkerFaceColor',colors(7,:),'MarkerFaceAlpha',measured.alpha,'MarkerEdgeColor','none');
    assert(isequal(h.XData(:),measured.x(~low)));handles(end+1)=h;labels{end+1}='Measured';
end
h=scatter(ax,measured.x(low),measured.y(low),area(low),'d','filled',...
    'MarkerFaceColor',colors(6,:),'MarkerFaceAlpha',measured.alpha,'MarkerEdgeColor','none');
assert(isequal(h.XData(:),measured.x(low)));assert(isequal(h.YData(:),measured.y(low)));
handles(end+1)=h;labels{end+1}='Measured, below 600 kPa';
xlabel(ax,'\theta_k, \circ','FontName','Arial','FontSize',12.75,'FontWeight','bold');
ylabel(ax,'Torque, N m','FontName','Arial','FontSize',10,'FontWeight','bold');
lg=legend(ax,handles,labels,'FontName','Arial','FontSize',9.75,'FontWeight','bold','Box','on');
lg.Units='points';lg.AutoUpdate='off';
if kind=="extensor",lg.Position=[216 287.16 194.25 37.215];else,lg.Position=[64.5 55.375 194.25 48.75];end
drawnow;
assert(isequal(h1.XData(:),design.x(:))&&isequal(h1.YData(:),design.y(:)));
assert(isequal(h2.XData(:),human.x(:))&&isequal(h2.YData(:),human.y(:)));
assert(numel(findall(ax,'Type','scatter'))==1+any(~low));
exportgraphics(f,fullfile(outputDir,kind+'_validation.pdf'),'ContentType','vector');
artifactDir=outputDir;
if outputDir==string(chapter),artifactDir=string(here);end
savefig(f,fullfile(artifactDir,kind+'_validation.fig'));
audit=struct('kind',kind,'measured_count',numel(pressure),'below_600_count',sum(low),...
    'pressure_kPa',pressure,'legend',{labels},'low_color',colors(6,:),...
    'design_samples',numel(design.x),'human_samples',numel(human.x));
fid=fopen(fullfile(artifactDir,kind+'_matlab_check.json'),'w');fprintf(fid,'%s',jsonencode(audit));fclose(fid);
end
function s=pick(series,name)
for i=1:numel(series)
    if iscell(series),candidate=series{i};else,candidate=series(i);end
    if strcmp(candidate.name,name),s=candidate;return;end
end
error('Missing series %s',name);
end
