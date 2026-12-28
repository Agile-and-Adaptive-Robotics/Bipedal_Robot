function dbg_xml()
doc = xmlread('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim');
root = doc.getDocumentElement();
jn = root.getElementsByTagName('CustomJoint');
fprintf('num joints %d\n', jn.getLength());
for i = 0:min(3, jn.getLength()-1)
    it = jn.item(i);
    fprintf('joint %d: attr=%s class=%s\n', i, char(it.getAttribute('name')), class(it));
    sc = it.getElementsByTagName('socket_child_frame');
    fprintf('  child tags: %d\n', sc.getLength());
    if sc.getLength() > 0
        e = sc.item(0);
        fprintf('  first: class=%s name=%s text=%s\n', class(e), char(e.getNodeName()), char(e.getTextContent()));
    end
end
% check fr_xmlChild behavior on the first joint
c = it.getChildNodes();
for k = 0:c.getLength()-1
    ch = c.item(k);
    fprintf('   child type=%d name=%s\n', ch.getNodeType(), char(ch.getNodeName()));
end
end
