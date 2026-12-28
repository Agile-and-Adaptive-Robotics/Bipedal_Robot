function export_reflexes(varargin)
here=fileparts(mfilename('fullpath'));
addpath(here);set(groot,'DefaultFigureVisible','off');
if isempty(varargin),varargin={'arm_ii','knee'};end
for key=varargin
    tag=key{1};name=fullfile(here,[tag '_sns_gui']);
    tic;
    app=open_reflex(tag,false);
    cleanup=onCleanup(@()delete(app.f));
    app.cbBlockClick(1);app.cbEdgeClick(1);
    app.selType='none';app.selIdx=0;app.fillPropertyPanel();app.draw();
    app.saveJson([name '.json']);
    S=jsondecode(fileread([name '.json']));
    expected=jsondecode(fileread(fullfile(here,[tag '.json'])));
    assert(isequal(orderfields(S.neurons),orderfields(expected.neurons)));
    assert(isequal(orderfields(S.synapses),orderfields(expected.synapses)));
    for k=1:numel(S.synapses)
        e=S.synapses(k);
        assert(isfield(app.wires,[e.src '_to_' e.dst]),'Missing pathway');
    end
    assert(numel(fieldnames(app.wires))==numel(S.synapses));
    assert(numel(fieldnames(app.glyphs))==numel(S.neurons));
    % An open excitatory triangle meets the line at its apex and the target
    % at its base. Include the marker in the legend in the shape count.
    patches=findobj(app.ax,'Type','patch');
    verts={};
    for j=1:numel(patches)
        if numel(patches(j).XData)==3 && isequal(patches(j).FaceColor,[1 1 1])
            verts{end+1}=[patches(j).XData(:) patches(j).YData(:)];
        end
    end
    expectedCount=0;
    for j=1:numel(S.synapses)
        syn=S.synapses(j); if syn.Esyn_mV < 0,continue;end
        expectedCount=expectedCount+1;
        wire=app.wires.([syn.src '_to_' syn.dst]);
        target=wire(end,:);unit=target-wire(end-1,:);unit=unit/norm(unit);normal=[-unit(2) unit(1)];
        ideal=[target-22*unit;target+12*normal;target-12*normal];
        assert(sum(cellfun(@(v)max(abs(v-ideal),[],'all')<1e-6,verts))==1,'Wrong triangle for %s',syn.src);
    end
    assert(numel(verts)==expectedCount+1);
    count=2+2*strcmp(tag,'knee');
    assert(numel(findobj(app.ax,'Type','text','String','GTO'))==count);
    if strcmp(tag,'knee')
        assert(numel(findobj(app.ax,'Type','text','String','Spindle'))==4);
        for node={'MN_VM','MN_VL','MN_VI','MN_flex'}
            assert(sum(strcmp({S.synapses.dst},node{1}))==5);
        end
    end
    layout=struct('neurons',app.glyphs,'wires',app.wires,'positions',{[{app.blocks.name};num2cell([app.blocks.x]);num2cell([app.blocks.y])]'});
    fp=fopen([name '_layout.json'],'w');fprintf(fp,'%s',jsonencode(layout,'PrettyPrint',true));fclose(fp);
    drawnow;
    fprintf('drawing %s, scale %.6f, %d neurons, %d signed synapses\n',tag,app.scale,numel(app.blocks),numel(app.edges));
    exportgraphics(app.ax,[name '.png'],'Resolution',300,'BackgroundColor','white');
    exportgraphics(app.ax,[name '.pdf'],'ContentType','vector','BackgroundColor','white');
    clear cleanup
    fprintf('verified %s in %.3f seconds\n',tag,toc);
end
end

