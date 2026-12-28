function dbg_xml3()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/kin');
doc = xmlread('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim');
root = doc.getDocumentElement();
jn = root.getElementsByTagName('CustomJoint');
for i = 0:jn.getLength()-1
    it = jn.item(i);
    nm = char(it.getAttribute('name'));
    pf = fr_xmlChild(it, 'socket_parent_frame');
    cf = fr_xmlChild(it, 'socket_child_frame');
    fprintf('%02d %s parent=[%s] child=[%s]\n', i, nm, ...
        class(pf), class(cf));
    if isempty(pf) || isempty(cf)
        fprintf('   MISSING socket element\n');
    else
        fprintf('   p=[%s] c=[%s]\n', strtrim(char(pf.getTextContent())), ...
            strtrim(char(cf.getTextContent())));
    end
end
end
