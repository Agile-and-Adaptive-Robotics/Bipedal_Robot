classdef ReflexCanvas < SNSGui
% SNSGui with a persistent antagonist layout and explicit transducer symbols.
% Neuronal and synaptic parameters use the base editor and base JSON format.
properties
    kind = ''
    ready = false
    H = 814
    W = 1440
    scale = .5
    glyphs
    wires
    panel
    ink = [.08 .18 .25]
    signal = [.03 .38 .45]
    command = [.65 .245 .15]
end
methods
    function app=ReflexCanvas(path,visible)
        app@SNSGui();
        app.f.Visible='off';
        screen=get(groot,'ScreenSize');
        if visible,app.f.Position=[16 28 min(1480,max(940,screen(3)-50)) min(760,max(570,screen(4)-122))];
        else,app.f.Position=[25 32 1980 1420];end
        app.f.Name='SNSGui   |   Reflex circuits';
        app.ax.Toolbar.Visible='off';
        % The stock Build button creates a neural subsystem only and may
        % overwrite its default target. Keep Build outside this figure.
        buttons=findall(app.f,'Type','uibutton');
        for i=1:numel(buttons)
            if strcmp(buttons(i).Text,'Build Simulink model')
                buttons(i).Text='Export figure';
                buttons(i).ButtonPushedFcn=@(~,~)app.saveFigure();
            end
        end
        app.loadJson(path);
        if visible,app.f.Visible='on';end
        drawnow;
        app.draw();
    end
    function loadJson(app,path)
        app.ready=false;
        loadJson@SNSGui(app,path);
        names={app.blocks.name};
        app.W=1440;
        if numel(names)==18 && all(ismember({'MN_VM','MN_VL','MN_VI'},names))
            app.kind='knee';app.W=1860;app.H=1510;
        elseif numel(names)==16 && ismember('II_I_ext',names)
            app.kind='single_pair';app.H=814;
        elseif numel(names)==14 && ismember('II_I_bi',names)
            app.kind='arm_ii';app.H=1048;
        elseif numel(names)==6 && ismember('MN_biceps',names)
            app.kind='arm';app.H=735;
        else
            app.kind='';return
        end
        app.makeLayout();
        app.ready=true;
        app.draw();
        app.setStatus('Select a neuron or synapse to edit. Save JSON stores the neural circuit.');
    end
    function newCircuit(app)
        app.ready=false;app.kind='';
        newCircuit@SNSGui(app);
        app.ax.YDir='normal';app.ax.XLim=[0 100];app.ax.YLim=[0 100];app.ax.Visible='on';
    end
    function saveFigure(app)
        [p,d]=uiputfile('*.pdf','Export diagram',[app.kind '_sns_gui.pdf']);
        if isequal(p,0),return;end
        app.selType='none';app.draw();
        exportgraphics(app.ax,fullfile(d,p),'ContentType','vector','BackgroundColor','white');
    end
    function makeLayout(app)
        app.glyphs=struct();app.wires=struct();
        if strcmp(app.kind,'knee'),app.vastiLayout();return;end
        for right=[false true]
            x=@(u)u+double(right)*(app.W-2*u);
            p=@(pts)[x(pts(:,1)) pts(:,2)];
            if strcmp(app.kind,'single_pair')
                if ~right,s='ext';o='flex';else,s='flex';o='ext';end
                n=@(tag)[tag '_' s];op=@(tag)[tag '_' o];
                app.placeCell(n('SN_Ia'),x(334),146,56,'Ia','sense');
                app.placeCell(n('SN_II'),x(334),282,56,'II','sense');
                app.placeCell(n('SN_Ib'),x(334),669,56,'Ib','sense');
                app.placeCell(n('IaIN'),x(531),146,78,'Ia IN','int');
                app.placeCell(n('II_I'),x(531),282,88,'II inh. IN','int');
                app.placeCell(n('II_E'),x(334),404,84,'II exc. IN','int');
                app.placeCell(n('IbIN'),x(531),669,78,'Ib IN','int');
                app.placeCell(n('MN'),x(334),527,70,'MN','motor');
                app.route(n('SN_Ia'),n('IaIN'),p([390 146;453 146]));
                app.route(n('SN_Ia'),n('MN'),p([303 173;223 215;223 449;295 501]));
                app.route(n('IaIN'),op('IaIN'),p([604 135;836 135]+[0 right*22;0 right*22]));
                app.route(n('IaIN'),op('MN'),p([531 179;531 206;626 206;857 443;943 443;1069 500]));
                app.route(n('SN_II'),n('II_E'),p([334 315;334 371]));
                app.route(n('SN_II'),n('II_I'),p([390 282;443 282]));
                app.route(n('II_E'),n('MN'),p([334 437;334 494]));
                app.route(n('II_I'),op('MN'),p([531 315;531 367;618 367;809 527;1036 527]));
                app.route(n('SN_Ib'),n('IbIN'),p([390 669;453 669]));
                app.route(n('IbIN'),op('IbIN'),p([604 658;836 658]+[0 right*22;0 right*22]));
                app.route(n('IbIN'),n('MN'),p([531 636;531 594;382 551]));
            else
                if ~right,s='bi';mus='biceps';opp='triceps';else,s='tri';mus='triceps';opp='biceps';end
                ia=['SN_Ia_' s];ib=['SN_Ib_' s];mn=['MN_' mus];
                y=242+288*strcmp(app.kind,'arm_ii');
                app.placeCell(ia,x(396),135,56,'Ia','sense');
                app.placeCell(mn,x(396),y,70,'MN','motor');
                if strcmp(app.kind,'arm_ii')
                    n=@(tag)[tag '_' s];
                    app.placeCell(ib,x(194),398,56,'Ib','sense');
                    app.placeCell(n('SN_II'),x(396),259,56,'II','sense');
                    app.placeCell(n('IaIN'),x(575),135,80,'Ia IN','int');
                    app.placeCell(n('II_I'),x(575),259,95,'II inh. IN','int');
                    app.placeCell(n('II_E'),x(396),395,95,'II exc. IN','int');
                    app.route(ib,mn,p([239 418;270 441;270 530;326 530]));
                    app.route(ia,n('IaIN'),p([452 135;495 135]));
                    app.route(ia,mn,p([365 162;290 203;290 467;358 502]));
                    app.route(n('IaIN'),['MN_' opp],p([575 168;575 190;637 190;830 462;947 462;1006 502]));
                    app.route(n('SN_II'),n('II_E'),p([396 292;396 362]));
                    app.route(n('SN_II'),n('II_I'),p([452 259;480 259]));
                    app.route(n('II_E'),mn,p([396 428;396 497]));
                    app.route(n('II_I'),['MN_' opp],p([575 292;575 325;626 325;829 530;974 530]));
                else
                    app.placeCell(ib,x(396),y+129,56,'Ib','sense');
                    app.route(ib,mn,p([396 y+96;396 y+33]));
                    app.route(ia,mn,p([396 168;396 y-33]));
                    app.route(ia,['MN_' opp],p([452 135;578 135;860 y;974 y]));
                end
            end
        end
    end
    function vastiLayout(app)
        for right=[false true]
            x=@(u)u+double(right)*(1900-2*u);
            p=@(pts)[x(pts(:,1)) pts(:,2)];
            if ~right,s='ext';o='flex';else,s='flex';o='ext';end
            n=@(tag)[tag '_' s];op=@(tag)[tag '_' o];
            app.placeCell(n('SN_Ib'),x(424),135,56,'Ib','sense');
            app.placeCell(n('SN_Ia'),x(424),271,56,'Ia','sense');
            app.placeCell(n('SN_II'),x(424),412,56,'II','sense');
            app.placeCell(n('IbIN'),x(724),135,86,'Ib IN','int');
            app.placeCell(n('IaIN'),x(724),271,86,'Ia IN','int');
            app.placeCell(n('II_I'),x(724),412,114,'II inh. IN','int');
            app.placeCell(n('II_E'),x(424),550,108,'II exc. IN','int');
            app.route(n('SN_Ib'),n('IbIN'),p([480 135;638 135]));
            app.route(n('IbIN'),op('IbIN'),p([645+160 122;1095 122]+[0 right*26;0 right*26]));
            app.route(n('SN_Ia'),n('IaIN'),p([480 271;638 271]));
            app.route(n('IaIN'),op('IaIN'),p([805 258;1095 258]+[0 right*26;0 right*26]));
            app.route(n('SN_II'),n('II_E'),p([424 445;424 517]));
            app.route(n('SN_II'),n('II_I'),p([480 412;610 412]));
        end
        app.placeCell('MN_flex',1438,948,147,'MN BF short','motor');
        app.route('SN_Ia_flex','MN_flex',[1510 297;1620 350;1620 637;1526 725;1526 906]);
        app.route('II_E_flex','MN_flex',[1476 583;1482 702;1482 906]);
        app.route('IaIN_ext','MN_flex',[724 304;724 337;858 337;1050 571;1252 571;1350 669;1350 906]);
        app.route('II_I_ext','MN_flex',[724 445;724 483;843 483;1055 687;1310 687;1394 778;1394 906]);
        app.route('IbIN_flex','MN_flex',[1110+122 160;1320 205;1320 525;1438 643;1438 906]);
        srcs={'SN_Ia_ext','II_E_ext','IbIN_ext','II_I_flex','IaIN_flex'};
        paths={ [390 297;310 350;310 679], [424 583;424 721], ...
                [668 160;574 205;574 763], ...
                [1176 445;1176 483;1057 483;770 630;770 805], ...
                [1176 304;1176 337;1042 337;854 571;854 847] };
        names={'VM','VL','VI'};
        for k=1:3
            xx=280+360*(k-1);
            name=['MN_' names{k}];
            app.placeCell(name,xx,948,127,['MN ' names{k}],'motor');
            for j=1:5
                xxport=xx+44*(j-3);
                app.route(srcs{j},name,[paths{j};xxport paths{j}(end,2);xxport 906]);
            end
        end
    end
    function placeCell(app,n,x,y,r,label,kind)
        k=find(strcmp({app.blocks.name},n));assert(isscalar(k));
        app.blocks(k).x=x;app.blocks(k).y=y;
        app.glyphs.(n)=struct('r',r,'text',label,'kind',kind);
    end
    function route(app,a,b,xy)
        app.wires.([a '_to_' b])=xy;
    end
    function draw(app)
        if ~app.ready || isempty(app.kind),draw@SNSGui(app);return;end
        a=app.ax;cla(a);hold(a,'on');a.Visible='off';a.YDir='reverse';a.XGrid='off';a.YGrid='off';
        a.DataAspectRatio=[1 1 1];a.XLim=[0 app.W];a.YLim=[0 app.H];
        drawnow limitrate
        wh=a.Position(3:4);
        app.scale=max(.12,min(wh./[app.W app.H])*72/get(groot,'ScreenPixelsPerInch'));
        draw@SNSGui(app);
        % SNSGui.draw clears the canvas. Render physical elements
        % behind the native neural layer to preserve unambiguous crossings.
        kids=a.Children;app.mechanics();
        num=numel(kids);a.Children=[kids;a.Children(1:end-num)];
        if strcmp(app.kind,'knee')
            for j=1:5
                yy=679+42*(j-1);
                tx=[310 424 574 770 854];
                app.junction(tx(j),yy,app.ink);
                app.junction(640+(j-3)*44,yy,app.ink);
            end
        end
        a.Visible='off';
    end
    function label(app,x,y,t,sz,bold,col)
        if nargin<7,col=app.ink;end
        if strcmp(app.kind,'knee'),sz=max(sz,42);
        elseif strcmp(app.kind,'arm_ii'),sz=max(sz,33);end
        if bold,w='bold';else,w='normal';end
        text(app.ax,x,y,t,'Color',col,'Interpreter','none','FontName','Arial','FontUnits','points','FontSize',sz*app.scale,'FontWeight',w,'HorizontalAlignment','center','VerticalAlignment','middle','HitTest','off');
    end
    function drawBlockGlyph(app,k,b,sel)
        if ~app.ready || ~isfield(app.glyphs,b.name)
            drawBlockGlyph@SNSGui(app,k,b,sel);return;
        end
        node=app.glyphs.(b.name);
        switch node.kind
            case 'sense',fc=[.85 .93 .95];
            case 'int',fc=[1 .95 .78];
            case 'motor',fc=[.99 .84 .77];
        end
        if sel,fc=[.64 .87 1];end
        t=linspace(0,2*pi,96);
        radiusY=33+14*(strcmp(app.kind,'knee') && strcmp(node.kind,'motor'));
        if strcmp(app.kind,'knee') && strcmp(node.kind,'motor')
            u=sign(cos(t)).*abs(cos(t)).^.28;v=sign(sin(t)).*abs(sin(t)).^.28;
            app.gPatch(k,b.x+node.r*u,b.y+42*v,fc);
        else
            app.gPatch(k,b.x+node.r*cos(t),b.y+radiusY*sin(t),fc);
        end
        h=app.ax.Children(1);
        h.EdgeColor=app.ink;h.LineWidth=app.scale*(2.4+3*sel);
        app.label(b.x,b.y,node.text,31+5*strcmp(app.kind,'knee'),true);
    end
    function drawEdge(app,k,src,dst,e,sel)
        key=[src.name '_to_' dst.name];
        if ~app.ready,drawEdge@SNSGui(app,k,src,dst,e,sel);return;end
        if isfield(app.wires,key)
            xy=app.wires.(key);
        else
            p=[src.x src.y];q=[dst.x dst.y];u=(q-p)/max(1,norm(q-p));
            xy=[p+34*u;q-34*u];
        end
        if app.paramValue(e.params,'Esyn',-72)>=0,type='exc';else,type='inh';end
        color=app.ink;if sel,color=[0 .46 .84];end
        if strcmp(app.kind,'knee') && ismember(dst.name,{'MN_VM','MN_VL','MN_VI'})
            % The three extensor axons share their inputs. Draw one common
            % branch from each sensory or interneuron output. Preserve
            % each full polyline for editing and highlighting.
            if strcmp(dst.name,'MN_VM')
                
                far=app.wires.([src.name '_to_MN_VI']);
                app.link(far(1:end-2,:),'plain',color,0);
                app.link([xy(end-1,:);far(end-1,:)],'plain',color,0);
            end
            if ~sel,xy=xy(end-1:end,:);end
        end
        app.link(xy,type,color,k);
    end
    function link(app,xy,type,col,idx)
        if nargin<5,idx=0;end
        a=app.ax;s=app.scale;
        plot(a,xy(:,1),xy(:,2),'-','LineWidth',s*10,'Color','white','HitTest','off');
        h=plot(a,xy(:,1),xy(:,2),'-','LineWidth',s*3.3,'Color',col,'HitTest','off');
        if idx,h.HitTest='on';h.ButtonDownFcn=@(~,~)app.cbEdgeClick(idx);end
        if strcmp(type,'plain'),return;end
        t=xy(end,:);u=t-xy(end-1,:);u=u/norm(u);n=[-u(2) u(1)];
        switch type
            case 'inh'
                th=linspace(0,2*pi,64);p=t-11*u+11*[cos(th(:)) sin(th(:))];c=col;
            case 'exc'
                p=[t-22*u;t+12*n;t-12*n];c=[1 1 1];
            otherwise
                p=[t;t-23*u+10.5*n;t-19*u;t-23*u-10.5*n];c=col;
        end
        h=patch(a,p(:,1),p(:,2),c,'EdgeColor',col,'LineWidth',2.6*s,'HitTest','off');
        if idx,h.HitTest='on';h.ButtonDownFcn=@(~,~)app.cbEdgeClick(idx);end
    end
    function capsule(app,x,y,name,w)
        s=app.scale;
        app.gCapsule(1,x,y,name,[.83 .96 .93],w,35+3*strcmp(app.kind,'knee'));
        h=app.ax.Children;
        h(1).FontUnits='points';
        h(1).FontSize=(33+8*strcmp(app.kind,'knee'))*s;
        % Keep the receptor tips narrow with clear space for print labels.
        t=(h(2).XData-x)./w;
        h(2).YData=y+sign(h(2).YData-y).*(1-abs(t).^5).*(35+3*strcmp(app.kind,'knee'));h(1).FontWeight='bold';h(1).Color=app.signal;h(1).Interpreter='none';
        h(2).EdgeColor=app.signal;h(2).LineWidth=2.5*s;h(2).ButtonDownFcn=[];h(2).HitTest='off';
    end
    function actuator(app,x,y,w,kind)
        n=numel(app.ax.Children);
        app.gMuscle(1,x,y,w,w/2.25,sns_icon_geom(kind));
        v=app.ax.Children;
        for k=1:numel(v)-n
            v(k).HitTest='off';v(k).ButtonDownFcn=[];v(k).LineWidth=v(k).LineWidth*app.scale*2.2;v(k).PickableParts='none';
        end
    end
    function junction(app,x,y,col)
        t=linspace(0,2*pi,40);
        patch(app.ax,x+6*cos(t),y+6*sin(t),col,'EdgeColor',col,'HitTest','off');
    end
    function vastiMechanics(app)
        a=app.ax;
        app.label(486,46,'Knee extensors',46,true);
        app.label(1414,46,'Knee flexor',46,true);
        sig=@(pts)app.link(pts,'sig',app.signal);
        cmd=@(pts)app.link(pts,'cmd',app.command);
        % The three proprioceptive currents are averaged separately
        % across VM, VL, and VI, with no averaging of muscle forces.
        labels={'Mean Ib','Mean Ia','Mean II'};
        yy=[135 271 412];
        lane=[15 45 75]; dy=[1365 1265 1315];offset=[90 -122 -68];
        for j=1:3
            sig([lane(j) dy(j);lane(j) yy(j);115 yy(j)]);
            rectangle('Parent',a,'Position',[115 yy(j)-35 181 70],'Curvature',.25,...
                'FaceColor',[.94 .98 .97],'EdgeColor',app.signal,'LineWidth',2.5*app.scale,'HitTest','off');
            app.label(205,yy(j),labels{j},36,true,app.signal);
            sig([296 yy(j);368 yy(j)]);
            app.link([1000+offset(j) dy(j);lane(j) dy(j)],'plain',app.signal);
        end
        for x=[280 640 1000 1438]
            cmd([x 990;x 1040]);
            sig([x-29 1099;x-87 1151]);
            sig([x+29 1099;x+87 1151]);
            app.actuator(x,1071,184,'BIO');
            if x~=1438
                for j=1:3
                    xx=x+offset(j);
                    app.link([xx 1214;xx dy(j)],'plain',app.signal);
                end
                app.label(x-151,1235,'Ia',31,true,app.signal);
                app.label(x-35,1235,'II',31,true,app.signal);
            else
                sig([x+90 1220;x+90 1350;1840 1350;1840 135;1532 135]);
                sig([x-122 1214;x-122 1310;1790 1310;1790 271;1532 271]);
                sig([x-68 1214;x-68 1260;1740 1260;1740 412;1532 412]);
                app.label(x-151,1235,'Ia',31,true,app.signal);
                app.label(x-35,1235,'II',31,true,app.signal);
            end
            app.capsule(x-92,1183,'Spindle',89);
            app.capsule(x+90,1183,'GTO',75);
        end
        for j=1:3
            for x=[280 640]
                app.junction(x+offset(j),dy(j),app.signal);
            end
        end
        yy=app.H-60;
        plot(a,[18 app.W-18],[yy-51 yy-51],'-','LineWidth',1.7*app.scale,'Color',[.7 .78 .79]);
        app.link([22 yy;91 yy],'exc',app.ink);app.label(228,yy,'Excitatory',37,false);
        app.link([359 yy;425 yy],'inh',app.ink);app.label(545,yy,'Inhibitory',37,false);
        app.link([684 yy;751 yy],'sig',app.signal);app.label(880,yy,'Feedback',37,false);
        app.link([1009 yy;1076 yy],'cmd',app.command);app.label(1275,yy,'Motor command',37,false);
        plot(a,[1490 1570],[yy yy],'-','LineWidth',3.3*app.scale,'Color',app.ink);
        plot(a,[1530 1530],[yy yy+21],'-','LineWidth',3.3*app.scale,'Color',app.ink);
        app.junction(1530,yy,app.ink);app.label(1697,yy,'Junction',37,false);
    end
    function armFull(app)
        a=app.ax;
        for right=[false true]
            x=@(u)u+double(right)*(app.W-2*u);
            p=@(pts)[x(pts(:,1)) pts(:,2)];
            sig=@(pts)app.link(p(pts),'sig',app.signal);
            cmd=@(pts)app.link(p(pts),'cmd',app.command);
            if right,head='Triceps BPA';else,head='Biceps BPA';end
            app.label(x(334),41,head,39,true);
            sig([701 743;701 923;17 923;17 135;96 135]);
            sig([650 743;650 851;51 851;51 259;96 259]);
            sig([276 135;340 135]);sig([276 259;340 259]);
            app.capsule(x(186),135,'Spindle',90);app.capsule(x(186),259,'Spindle',90);
            app.label(x(345),895,'Angle and angular velocity',31,false,app.signal);
            app.label(x(305),824,'Angle',31,false,app.signal);
            sig([182 495;182 431]);
            app.capsule(x(182),530,'GTO',67);
            sig([301 678;182 678;182 565]);
            app.label(x(260),612,'Tension',29,false,app.signal);
            cmd([396 563;396 646]);
            cmd([491 678;589 678]);
            app.label(x(533),631,'Torque',29,false,app.command);
            sig([609 743;609 786;396 786;396 709]);
            app.label(x(503),754,'BPA length',30,false,app.signal);
            app.actuator(x(396),678,201,'BPA');
        end
        rectangle('Parent',a,'Position',[589 612 262 131],'Curvature',.18,'FaceColor',[.945 .956 .97],'EdgeColor',app.ink,'LineWidth',2.4*app.scale);
        app.label(720,677,'Loaded elbow',32,true);
        app.label(720,549,'Cup load',31,false);
        app.link([720 572;720 612],'sig',app.command);
    end
    function mechanics(app)
        a=app.ax;
        plot(a,[1 app.W-1 app.W-1 1 1],[1 1 app.H-1 app.H-1 1],'-','LineWidth',.5,'Color','white','HitTest','off');
        if strcmp(app.kind,'knee'),app.vastiMechanics();return;end
        if strcmp(app.kind,'arm_ii'),app.armFull();else
        for right=[false true]
            x=@(u)u+double(right)*(app.W-2*u);
            p=@(pts)[x(pts(:,1)) pts(:,2)];
            sig=@(pts)app.link(p(pts),'sig',app.signal);
            cmd=@(pts)app.link(p(pts),'cmd',app.command);
            if strcmp(app.kind,'single_pair')
                if right,head='Biceps femoris (short head)';else,head='Vastus medialis';end
                app.label(x(331),42,head,36,true);
                sig([99 499;99 420;17 420;17 146;52 146]);
                sig([133 495;133 317]);
                sig([133 559;133 634]);
                sig([214 146;278 146]);sig([214 282;278 282]);sig([214 669;278 669]);
                cmd([264 527;224 527]);
                app.capsule(x(133),146,'Spindle',81);
                app.capsule(x(133),282,'Spindle',81);
                app.capsule(x(133),669,'GTO',81);
                app.actuator(x(133),527,182,'BIO');
            else
                if right,head='Triceps BPA';else,head='Biceps BPA';end
                app.label(x(315),42,head,36,true);
                full=strcmp(app.kind,'arm_ii');
                y=242+214*full; % motor neuron and actuator
                % Sensor inputs follow ElbowModel ports 1 and 2. The force
                % sensor receives the local BPA force directly.
                if full
                    sig([703 759;703 874;18 874;18 135;104 135]);
                    sig([635 759;635 810;48 810;48 248;104 248]);
                    sig([284 248;340 248]);
                    app.capsule(x(194),248,'Spindle',90);
                    app.label(x(338),785,'Angle',29,false,app.signal);
                else
                    sig([675 y+303;675 y+354;23 y+354;23 135;104 135]);
                end
                app.label(x(337),y+354+64*full-25,'Angle and angular velocity',28,false,app.signal);
                sig([284 135;340 135]);sig([260 y+129;340 y+129]);
                cmd([326 y;285 y]);
                sig([194 y+31;194 y+94]);
                app.label(x(265),y+64,'Tension',26,false,app.signal);
                % Torque enters the elbow. Elbow outputs 3 and 4 give
                % the corresponding current actuator lengths in meters.
                cmd([125 y+17;106 y+41;106 y+201;594 y+201]);
                sig([594 y+275;76 y+275;76 y;103 y]);
                app.label(x(305),y+175,'Torque',28,false,app.command);
                app.label(x(316),y+250,'BPA length',28,false,app.signal);
                app.capsule(x(194),135,'Spindle',90);
                app.capsule(x(194),y+129,'GTO',66);
                app.actuator(x(194),y,192,'BPA');
            end
        end
        if startsWith(app.kind,'arm')
            y=242+214*strcmp(app.kind,'arm_ii');
            rectangle('Parent',a,'Position',[594 y+172 252 131],'Curvature',.20,'FaceColor',[.945 .956 .97],'EdgeColor',app.ink,'LineWidth',2*app.scale);
            app.label(720,y+237,'Loaded elbow',31,true);
            app.label(720,y+113,'Cup load',28,false);
            app.link([720 y+133;720 y+172],'sig',app.command);
        end
        end
        y=app.H-40;
        plot(a,[18 1422],[y-37 y-37],'-','LineWidth',1.7*app.scale,'Color',[.7 .78 .79]);
        app.link([62 y;125 y],'exc',app.ink);app.label(226,y,'Excitatory',29,false);
        app.link([380 y;443 y],'inh',app.ink);app.label(539,y,'Inhibitory',29,false);
        app.link([692 y;755 y],'sig',app.signal);app.label(861,y,'Feedback',29,false);
        app.link([1021 y;1084 y],'cmd',app.command);
        if startsWith(app.kind,'arm'),name='Command or load';else,name='Motor command';end
        app.label(1243,y,name,29,false);
    end
end
end

