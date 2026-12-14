"""Build the combined-model driver from Codex's stage driver without changing their file.

    D:\\Anaconda\\envs\\myo\\python.exe make_combo.py

Source: D:/temp/biw2l_lumbar_campaign_dec10/coupled/run.py (Codex, read only).
Output: D:/temp/queue_20261211/combo/combo_run.py
Adds: new leg pathways (experiment.leg_edges), per-step scaling of existing synapses (experiment.edge_scale),
group multipliers (experiment.group_scale), rig settings (experiment.rig), and recording of every rhythm, pattern and
bank cell (experiment.trace_all). Everything else is Codex's code, byte for byte.
"""
from pathlib import Path

SRC = Path(r"D:/temp/biw2l_lumbar_campaign_dec10/coupled/run.py")
DST = Path(r"D:/temp/queue_20261211/combo/combo_run.py")
s = SRC.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)


sub('"""Physical curriculum using the frozen cs_all_010 settings and an isolated in-process lumbar extension."""',
    '"""Combined BiW2Lvar+ trial: the fitted leg network with the in-network lumbar controller, new leg pathways and rig settings.\n\n'
    '    D:\\\\Anaconda\\\\envs\\\\myo\\\\python.exe combo_run.py <config json>\n\n'
    'Built from the lumbar-campaign stage driver (coupled/run.py). The "experiment" block keeps its keys and adds\n'
    'leg_edges [[source, target, gain uS, group], ...] (new synapses), edge_scale [[source prefix, target prefix, factor, group], ...]\n'
    '(per-step multiplier on existing synapses), group_scale {group: multiplier}, rig {...} (tether, vertical, lateral and\n'
    'rotation settings of the support rig) and trace_all (record every rhythm, pattern, posture and bank cell).\n"""')
sub("cfg=json.loads(CASE.read_text()); opt=cfg['experiment']",
    "cfg=json.loads(CASE.read_text()); opt=cfg['experiment']\n"
    "design_rig={}\n"
    "if opt.get('trace_all',True):\n"
    "    cfg['trace_cells']=json.loads(Path('D:/temp/queue_20261211/combo/cell_names.json').read_text());cfg.pop('verification_capture',None);cfg.pop('verification_sparse_currents',None)\n"
    "    CASE.write_text(json.dumps(cfg,indent=1))")
sub("net_ref=[]; state=[]; accumulated={}; electrical={}",
    "def _edge(e):return [str(e[0]),str(e[1]),float(e[2]),str(e[3]) if len(e)>3 else '']\n"
    "LEGS=[_edge(e) for e in opt.get('leg_edges',[]) if float(e[2])>0]\n"
    "GROUP=dict(opt.get('group_scale') or {})\n"
    "SCALE=[_edge(e) for e in opt.get('edge_scale',[]) if float(e[2])!=1.]\n"
    "net_ref=[]; state=[]; accumulated={}; electrical={}")
sub("            self.net.add_connection(BN._syn(max(float(g),1e-10),True),a,b)\n        super().compile(dt,graded_profile)",
    "            self.net.add_connection(BN._syn(max(float(g),1e-10),True),a,b)\n"
    "        for a,b,g,gr in LEGS:\n"
    "            if (self.idx[a],self.idx[b]) in existing:raise ValueError((a,b,'leg edge already exists; use edge_scale'))\n"
    "            self.net.add_connection(BN._syn(max(float(g)*GROUP.get(gr,1.),1e-10),True),a,b)\n"
    "        super().compile(dt,graded_profile)")
sub("    CASE.with_suffix('.wiring.json').write_text(json.dumps(n.lumbar_experiment,indent=2))",
    "    CASE.with_suffix('.wiring.json').write_text(json.dumps(n.lumbar_experiment,indent=2))\n"
    "    lind=np.array([ids(a,b) for a,b,g,gr in LEGS],int) if LEGS else np.zeros(0,int)\n"
    "    lval=np.array([g*GROUP.get(gr,1.) for a,b,g,gr in LEGS]) if LEGS else np.zeros(0)\n"
    "    sids=[];sfac=[]\n"
    "    for a,b,f,gr in SCALE:\n"
    "        for i in np.flatnonzero([n.names[p].startswith(a) and n.names[q].startswith(b) for p,q in zip(c.pre,c.post)]):sids.append(int(i));sfac.append(f*GROUP.get(gr,1.))\n"
    "    sids=np.array(sids,int);sfac=np.array(sfac)\n"
    "    # Synapses the controller reassigns every step are multiplied; any other keeps its built value times the factor.\n"
    "    reassigned=np.zeros(len(c.gmax),bool)\n"
    "    for attr in ('pfbank_edges','pf_internal_edges','direct_pf_edges','ankle_rg_edges','bi_edges','mn_edges','pf_edges','geom_edges','reflex_edges','reciprocal_edges','stand_edges','central_edges'):\n"
    "        reassigned[getattr(n,attr)]=True\n"
    "    sfix=~reassigned[sids] if len(sids) else np.zeros(0,bool)\n"
    "    sbase=np.array([c.gmax[i] for i,k in zip(sids,sfix) if k])\n"
    "    n.combo_experiment=dict(leg_edges=[(a,b,float(g)) for (a,b,g,gr),g in zip(LEGS,lval)],scaled_edges=[(n.names[c.pre[i]],n.names[c.post[i]],float(f)) for i,f in zip(sids,sfac)])\n"
    "    CASE.with_suffix('.combo_edges.json').write_text(json.dumps(n.combo_experiment,indent=1))")
sub("                c.gmax[out]=amplitudes*geometry\n",
    "                c.gmax[out]=amplitudes*geometry\n"
    "                c.gmax[lind]=lval*(float(np.clip(gate,0.,1.)) if opt.get('gate_legs',True) else 1.)\n"
    "                c.gmax[sids[~sfix]]*=sfac[~sfix]\n"
    "                c.gmax[sids[sfix]]=sbase*sfac[sfix]\n")
sub("                c.c.g_max_non[c.post[out],c.pre[out]]=c.gmax[out]\n",
    "                c.c.g_max_non[c.post[out],c.pre[out]]=c.gmax[out]\n"
    "                c.c.g_max_non[c.post[lind],c.pre[lind]]=c.gmax[lind]\n")
sub("# Reuse the archived sagittal rule with the same six POST inputs, passive spring scale, and force law.",
    "RIG=opt.get('rig') or {}\n"
    "if RIG:\n"
    "    _harness=R.apply_harness\n"
    "    def rig_harness(*args,**kwargs):\n"
    "        m=_harness(*args,**kwargs)\n"
    "        def js(name,k=None,c=None,ref=None):\n"
    "            j=m.joint(name)\n"
    "            if k is not None:m.jnt_stiffness[j.id]=float(k)\n"
    "            if c is not None:m.dof_damping[j.dofadr[0]]=float(c)\n"
    "            if ref is not None:m.qpos_spring[j.qposadr[0]]=float(ref)\n"
    "            design_rig[name]=[float(m.jnt_stiffness[j.id]),float(m.dof_damping[j.dofadr[0]]),float(m.qpos_spring[j.qposadr[0]])]\n"
    "        js('pelvis_tx',k=RIG.get('harness'),c=RIG.get('tether_damping'),ref=RIG.get('tether_ref'))\n"
    "        js('pelvis_ty',k=RIG.get('vertical_stiffness'),c=RIG.get('vertical_damping'))\n"
    "        js('pelvis_tz',k=RIG.get('lateral_stiffness'),c=RIG.get('lateral_damping'))\n"
    "        if 'pelvis_rot_scale' in RIG:\n"
    "            rs=float(RIG['pelvis_rot_scale'])\n"
    "            for name in ('pelvis_tilt','pelvis_list','pelvis_rotation'):\n"
    "                j=m.joint(name);m.jnt_stiffness[j.id]*=rs;m.dof_damping[j.dofadr[0]]*=rs**.5\n"
    "                design_rig[name]=[float(m.jnt_stiffness[j.id]),float(m.dof_damping[j.dofadr[0]]),float(m.qpos_spring[j.qposadr[0]])]\n"
    "        for name in ('pelvis_tilt','pelvis_list','pelvis_rotation','lumbar_extension','lumbar_bending','lumbar_rotation','hip_rotation_r','hip_rotation_l'):\n"
    "            if name+'_stiffness' in RIG or name+'_damping' in RIG:js(name,k=RIG.get(name+'_stiffness'),c=RIG.get(name+'_damping'))\n"
    "        return m\n"
    "    R.apply_harness=rig_harness\n"
    "# Reuse the archived sagittal rule with the same six POST inputs, passive spring scale, and force law.")
sub("finally:\n    runpy.run_path=native_run\n",
    "finally:\n    runpy.run_path=native_run\n    CASE.with_suffix('.rig.json').write_text(json.dumps(dict(rig=design_rig,options=RIG),indent=1))\n")
DST.write_text(s, encoding="utf8")
print("wrote", DST, len(s.splitlines()), "lines")
