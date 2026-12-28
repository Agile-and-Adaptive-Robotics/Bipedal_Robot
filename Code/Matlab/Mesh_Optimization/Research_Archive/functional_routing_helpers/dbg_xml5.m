function dbg_xml5()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/kin');
kin = struct();
kin.offsetFrames = struct();
doc = xmlread('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim');
root = doc.getDocumentElement();
offNodes = root.getElementsByTagName('PhysicalOffsetFrame');
for i = 0:offNodes.getLength()-1
    fn = offNodes.item(i);
    F = struct();
    F.name = char(fn.getAttribute('name'));
    F.body = stripP(fr_xmlChild(fn, 'socket_parent'));
    kin.offsetFrames.(F.name) = F;
end
fprintf('offsets: %d\n', numel(fieldnames(kin.offsetFrames)));
jn = root.getElementsByTagName('CustomJoint');
for i = 0:jn.getLength()-1
    it = jn.item(i);
    nm = char(it.getAttribute('name'));
    pf = stripP(fr_xmlChild(it, 'socket_parent_frame'));
    cf = stripP(fr_xmlChild(it, 'socket_child_frame'));
    fprintf('%s: p=[%s] c=[%s] pOwner=[%s] cOwner=[%s]\n', nm, pf, cf, ...
        fr_frameOwnerDbg(kin, pf), fr_frameOwnerDbg(kin, cf));
end
end

function b = fr_frameOwnerDbg(kin, frameName)
if ischar(frameName) && isfield(kin.offsetFrames, frameName)
    b = kin.offsetFrames.(frameName).body;
else
    b = sprintf('RAW:%s:%s', class(frameName), mat2str(frameName));
end
end

function p = stripP(n)
if isempty(n)
    p = 'MISSING';
    return
end
p = strrep(strrep(strtrim(char(n.getTextContent())), '/bodyset/', ''), ...
    '/jointset/', '');
end
