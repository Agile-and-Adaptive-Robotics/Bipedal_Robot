"""Freeze the three out-of-plane coordinates as a kinematic constraint, retaining the original root pose."""
from pathlib import Path
D=Path(__file__).resolve().parent
t=(D/'run.py').read_text()
def sub(a,b):
 global t
 assert t.count(a)==1,a
 t=t.replace(a,b)
sub("""    if air:
        # A root""","""    if not air:
        root.remove(root.find('keyframe'))
        body=root.find('.//body[@name="Root"]')
        body.remove(body.find('freejoint'))
        body.set('pos',' '.join(str(z) for z in d.qpos[:3]))
        body.set('quat','0.7071067811865476 0.7071067811865476 0 0')
        for k,(name,kind,axis) in enumerate([('forward','slide','1 0 0'),('vertical','slide','0 1 0'),('pitch','hinge','0 0 -1')]):
            body.insert(k,ET.Element('joint',dict(name=name,type=kind,axis=axis,limited='false',damping='0',pos='0 0 0')))
        m,d=compile_body()
        assert m.nv==m.nq==11
        mujoco.mj_forward(m,d)
        np.testing.assert_allclose(d.xaxis[:3],[[1,0,0],[0,0,1],[0,1,0]],atol=1e-14)
    if air:
        # A root""")
sub("else 'ground.xml'","else 'plane.xml'")
a=t.index('            w=R@d.qvel')
b=t.index('        if pert and pert[1]',a)
t=t[:a]+'''            force=d.xfrc_applied[body]
            if guide:
                force[2]=max(0.,min(.985*W,-gz*(root[2]-Z)-cz*d.qvel[1]))
                force[4]=-gp*pitch-cp*d.qvel[2]
'''+t[b:]
sub('    config=locals().copy()',"""    assert stage in [4,5] and support==0 and pert is None
    config=locals().copy()""")
sub('saved=dict(settings=config','saved=dict(planar=True,settings=config')
sub("    np.savez(p,","    assert np.max(np.abs(tr['guide'][:,[0,1,3,5]]))==0\n    if stage==5:assert not np.any(tr['guide'])\n    np.savez(p,")
sub("    check(f'{tag} stage", "    check(f'{tag} planar stage")
t=t.split("if __name__=='__main__':")[0]
(D/'plane.py').write_text(t)
