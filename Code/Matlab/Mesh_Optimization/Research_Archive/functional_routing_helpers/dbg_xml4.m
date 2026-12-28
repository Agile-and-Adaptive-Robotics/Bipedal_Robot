function dbg_xml4()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/kin');
doc = xmlread('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim');
root = doc.getDocumentElement();
jn = root.getElementsByTagName('CustomJoint');
it = jn.item(1);
n = fr_xmlChild(it, 'socket_child_frame');
fprintf('returned class: %s, isempty %d\n', class(n), isempty(n));
if ~isempty(n)
    fprintf('name: %s\n', char(n.getNodeName()));
    fprintf('text: [%s]\n', char(n.getTextContent()));
end
end
