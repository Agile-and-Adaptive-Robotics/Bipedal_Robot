"""Combined BiW2Lvar+ trial: the fitted leg network with the in-network lumbar controller, new leg pathways and rig settings.

    D:\\Anaconda\\envs\\myo\\python.exe combo_run.py <config json>

Built from the lumbar-campaign stage driver (coupled/run.py). The "experiment" block keeps its keys and adds
leg_edges [[source, target, gain uS, group], ...] (new synapses), edge_scale [[source prefix, target prefix, factor, group], ...]
(per-step multiplier on existing synapses), group_scale {group: multiplier}, rig {...} (tether, vertical, lateral and
rotation settings of the support rig) and trace_all (record every rhythm, pattern, posture and bank cell).
"""
from pathlib import Path
import os,sys,json,hashlib
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
os.environ['CONDA_PREFIX']=str(Path(sys.executable).parent)
os.environ['AARL_NET']='w2lvar'
import numpy as np
import mujoco
ROOT=Path(__file__).resolve().parent
CASE=Path(sys.argv[1]).resolve()
cfg=json.loads(CASE.read_text()); opt=cfg['experiment']
design_rig={}
if opt.get('trace_all',True):
    cfg['trace_cells']=json.loads(Path('D:/temp/queue_20261211/combo/cell_names.json').read_text());cfg.pop('verification_capture',None);cfg.pop('verification_sparse_currents',None)
    CASE.write_text(json.dumps(cfg,indent=1))
H=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/hunt_training')
S=H.parent
sys.path[:0]=[str(H),str(S),str(S/'functional_gait2392')]
import controller as C, runner as R, build_network as BN
AXES=('lumbar_bending','lumbar_rotation','lumbar_extension')
MUSCLES=[a+'_'+s for a in ('ercspn','intobl','extobl')for s in ('r','l')]
PF=['PF_FUNC_LUM_'+a+'_'+p+'_mid'for a in 'XYZ'for p in ('P','N')]
RG=['RG_E_r','RG_F_r','RG_E_l','RG_F_l']
cells=RG+PF+['MN_'+m for m in MUSCLES]
SIDE={'r':1.,'l':-1.}
# Positive = right bend, left rotation, or extension. For rotation we route diagonal obliques;
# axial erector action is intentionally carried by the bending / sagittal channels instead.
families={'X':{'ercspn':3.80885,'intobl':9.38467,'extobl':6.2253},
          'Y':{'intobl':-3.61057,'extobl':2.60053}}
rhythm=[('RG_E_r',PF[0],opt['rg_gain']),('RG_E_l',PF[1],opt['rg_gain']),
        ('RG_E_l',PF[2],opt['rg_gain']),('RG_E_r',PF[3],opt['rg_gain'])]
if opt.get('axial_flexor_pair',False):
    split=opt.get('axial_flex_fraction',.5)
    rhythm[2]=('RG_E_l',PF[2],opt['rg_gain']*(1-split));rhythm[3]=('RG_E_r',PF[3],opt['rg_gain']*(1-split))
    rhythm.extend([('RG_F_r',PF[2],opt['rg_gain']*split),('RG_F_l',PF[3],opt['rg_gain']*split)])
if opt.get('reverse_axial_phase',False):
    rhythm=[(a,PF[3] if b==PF[2] else PF[2] if b==PF[3] else b,g)for a,b,g in rhythm]
hip=opt.get('hip_rg',0.)
if hip:
    for s in ('r','l'):
        rhythm.extend([(f'RG_E_{s}',f'PF_FUNC_HIP_X_P_{s}',hip),(f'RG_F_{s}',f'PF_FUNC_HIP_X_N_{s}',hip)])
def _edge(e):return [str(e[0]),str(e[1]),float(e[2]),str(e[3]) if len(e)>3 else '']
LEGS=[_edge(e) for e in opt.get('leg_edges',[]) if float(e[2])>0]
GROUP=dict(opt.get('group_scale') or {})
SCALE=[_edge(e) for e in opt.get('edge_scale',[]) if float(e[2])!=1.]
net_ref=[]; state=[]; accumulated={}; electrical={}
sensory=dict(u=[],g=[],t=[],V=[]); sensory_meta={}
class Lumbar(C.HuntNetwork):
    def compile(self,dt=None,graded_profile=None):
        existing={(x['source'],x['destination'])for x in self.net.connections}
        for a,b,g in rhythm:
            if (self.idx[a],self.idx[b]) in existing:raise ValueError((a,b,'unexpected pre-existing edge'))
            # Preserve structural identity in paired phase-off controls and eliminate only the specified transfer.
            self.net.add_connection(BN._syn(max(float(g),1e-10),True),a,b)
        for a,b,g,gr in LEGS:
            if (self.idx[a],self.idx[b]) in existing:raise ValueError((a,b,'leg edge already exists; use edge_scale'))
            self.net.add_connection(BN._syn(max(float(g)*GROUP.get(gr,1.),1e-10),True),a,b)
        super().compile(dt,graded_profile)
C.HuntNetwork=Lumbar
oldbuild=C.build
def build(*args,**kwargs):
    n=oldbuild(*args,**kwargs); c=n.compiled; net_ref.append(n)
    def ids(a,b):
        found=np.flatnonzero((c.pre==n.idx[a])&(c.post==n.idx[b]))
        assert len(found)==1,(a,b)
        return int(found[0])
    rind=np.array([ids(a,b)for a,b,g in rhythm],int)
    rgain=np.array([g for a,b,g in rhythm])*float(opt['phase_on'])
    out=[]; row=[]; actnames=[]; directions=[]; amplitudes=[]; neutral=[]
    for dim,aa in families.items():
        for mus in MUSCLES:
            group,s=mus.rsplit('_',1)
            if group not in aa: continue
            signed=SIDE[s]*aa[group];sg='P' if signed>0 else 'N'
            src=f'PF_FUNC_LUM_{dim}_{sg}_mid'
            out.append(ids(src,'MN_'+mus));row.append('XYZ'.index(dim));actnames.append(mus)
            neutral.append(abs(signed)*.01);directions.append(np.sign(signed))
            amplitudes.append(opt['bend_out'] if dim=='X' else opt['rotation_out'])
    out=np.array(out,int); directions=np.array(directions); neutral=np.array(neutral); amplitudes=np.array(amplitudes)
    n.lumbar_experiment=dict(RG_to_PF=[(a,b,float(g))for (a,b,_),g in zip(rhythm,rgain)],
        PF_to_MN=[(n.names[c.pre[j]],n.names[c.post[j]],float(g))for j,g in zip(out,amplitudes)])
    CASE.with_suffix('.wiring.json').write_text(json.dumps(n.lumbar_experiment,indent=2))
    lind=np.array([ids(a,b) for a,b,g,gr in LEGS],int) if LEGS else np.zeros(0,int)
    lval=np.array([g*GROUP.get(gr,1.) for a,b,g,gr in LEGS]) if LEGS else np.zeros(0)
    sids=[];sfac=[]
    for a,b,f,gr in SCALE:
        for i in np.flatnonzero([n.names[p].startswith(a) and n.names[q].startswith(b) for p,q in zip(c.pre,c.post)]):sids.append(int(i));sfac.append(f*GROUP.get(gr,1.))
    sids=np.array(sids,int);sfac=np.array(sfac)
    # experiment.scale_skip: [substring, ...]. A scaled synapse whose source or destination name contains one of them is
    # dropped from the list and keeps its built value (used to keep leg sensory gains off the trunk's own pathways).
    _skip=[str(x)for x in opt.get('scale_skip',[])]
    if _skip and len(sids):
        _keep=np.array([not any(x in n.names[c.pre[i]] or x in n.names[c.post[i]] for x in _skip) for i in sids],bool)
        sids=sids[_keep];sfac=sfac[_keep]
    # experiment.flip_edges: [[source prefix, destination prefix], ...]. Every synapse from a cell named by the first prefix
    # to a cell named by the second becomes inhibitory (it takes the reversal potential of the network's inhibitory synapses).
    _flip=np.zeros(0,int)
    for a,b in [tuple(str(v) for v in x) for x in opt.get('flip_edges',[])]:
        _flip=np.r_[_flip,np.flatnonzero([n.names[p].startswith(a) and n.names[q].startswith(b) for p,q in zip(c.pre,c.post)])]
    if len(_flip):
        _flip=np.unique(_flip).astype(int);c.reversal[_flip]=float(np.min(c.reversal))
    CASE.with_suffix('.flip.json').write_text(json.dumps(dict(count=int(len(_flip)),reversal=float(np.min(c.reversal)) if len(_flip) else None,
        pairs=opt.get('flip_edges',[])),indent=1))
    # Synapses the controller reassigns every step are multiplied; any other keeps its built value times the factor.
    reassigned=np.zeros(len(c.gmax),bool)
    for attr in ('pfbank_edges','pf_internal_edges','direct_pf_edges','ankle_rg_edges','bi_edges','mn_edges','pf_edges','geom_edges','reflex_edges','reciprocal_edges','stand_edges','central_edges'):
        reassigned[getattr(n,attr)]=True
    sfix=~reassigned[sids] if len(sids) else np.zeros(0,bool)
    sbase=np.array([c.gmax[i] for i,k in zip(sids,sfix) if k])
    n.combo_experiment=dict(leg_edges=[(a,b,float(g)) for (a,b,g,gr),g in zip(LEGS,lval)],scaled_edges=[(n.names[c.pre[i]],n.names[c.post[i]],float(f)) for i,f in zip(sids,sfac)])
    CASE.with_suffix('.combo_edges.json').write_text(json.dumps(n.combo_experiment,indent=1))
    native=n.step;holder={};nids=[n.idx[x]for x in cells]
    source_nodes=('Ia_','II_','Ib_','HEEL_','TOE_','TOEDF_','LOAD_','VEST_','AFF_','HUNT_AF_','BAL_','PT_')
    iain_idx=np.array([i for i,xx in enumerate(n.names)if xx.startswith('IaIN_')],int)
    sens_idx=np.array([i for i,xx in enumerate(n.names)if xx.startswith(source_nodes)],int)
    iain_edge=np.isin(c.pre,iain_idx)|np.isin(c.post,iain_idx)
    stage1_cut=np.flatnonzero(iain_edge|np.isin(c.pre,sens_idx)|np.isin(c.post,sens_idx))
    ports=list(n.inputs)
    commands=('ALPHA','GAMMA','DESC_','MLR')+(('HUNT_INIT_',)if opt.get('allow_rg_command',False) else ())
    masked_inputs=np.array([i for i,p in enumerate(ports) if not (p in ('DRIVE','POSTURE') or p.startswith(commands))],int)
    # Record every central muscle-afferent synapse and every incident Ia-inhibitory-interneuron synapse.
    central=np.array([v.startswith(('RG_','InE_','InF_','PF_'))for v in n.names],bool)
    central_aff=np.array([v.startswith(('Ia_','II_','Ib_'))for v in n.names],bool)[c.pre]&central[c.post]
    watch=np.flatnonzero(iain_edge|central_aff)
    reflex=bool(opt.get('reflex_probe',False))
    if reflex:
        source=n.idx['Ia_ercspn_r']
        reflex_inputs=np.flatnonzero((c.pre==source)&np.isin(c.post,iain_idx))
        reflex_cells=np.unique(c.post[reflex_inputs])
        reflex_outputs=np.flatnonzero(np.isin(c.pre,reflex_cells)&np.array([name.startswith('MN_') for name in n.names])[c.post])
        reflex_watch=np.r_[reflex_inputs,reflex_outputs].astype(int)
        reflex_names=np.unique(np.r_[source,reflex_cells,c.post[reflex_outputs]])
        info=dict(cells=[n.names[i]for i in reflex_names],edges=[(n.names[c.pre[i]],n.names[c.post[i]])for i in reflex_watch])
        CASE.with_suffix('.iain_wiring.json').write_text(json.dumps(info,indent=2))
    sens_on=bool(opt.get('capture_sensory',False)); probe=dict(max_ia_contact_g_uS=0.,max_IaIN_input_u=0.,max_Stage1_sensor_input=0.,max_IaIN_membrane_mV=0.,samples=0,disabled_incident_edges=int(iain_edge.sum()),disabled_sensory_and_IaIN_edges=int(len(stage1_cut)))
    if sens_on:sensory_meta.update(ports=ports,node_names=n.names,trace_cells=cells,edge_indices=watch,pre=[n.names[c.pre[i]] for i in watch],post=[n.names[c.post[i]] for i in watch],reversals=c.reversal[watch].copy(),elo=c.elo[watch].copy(),erange=c.erange[watch].copy())
    raw_forward=c.forward
    # Optional explicit delay of the new axial chemical synapses only. Each step replaces their instantaneous
    # current with the current from the same measured RG voltage at t-delay. The cell's other inputs are unchanged.
    delay_steps=int(round(opt.get('axial_neural_delay_s',0.)/.002))
    delay_id=rind[[b in PF[2:4] for a,b,g in rhythm]]
    delay_history=np.zeros((max(1,delay_steps),len(delay_id)));delay_counter=[0]
    strict=opt.get('strict_stage1',False) and cfg['stage']==1
    # experiment.own_rhythm: [[cell name prefix, persistent-sodium conductance uS, its time constant s, its switch-off mV], ...].
    # Each pattern cell named gets the rhythm cells' persistent-sodium current (Deng 2022, Table A1) with these three values.
    for pref,g_ion,tau_b,e_b in [tuple(x) for x in opt.get('own_rhythm',[])]:
        if float(g_ion)<=0.:continue
        def _set(key,i,v,a=None):
            arr=getattr(c.c,key)
            if arr.ndim==2:arr[0,i]=v
            else:arr[i]=v
        for i,name in enumerate(n.names):
            if not name.startswith(pref):continue
            src=n.idx['RG_E_'+name[-1]]
            for key in [k for k in dir(c.c) if k.startswith(('g_ion','e_ion','pow_','slope_','k_','e_a','e_b','e_c','tau_max'))]:
                arr=getattr(c.c,key);_set(key,i,arr[0,src] if arr.ndim==2 else arr[src])
            _set('g_ion',i,float(g_ion));_set('tau_max_b',i,float(tau_b));_set('e_b',i,float(e_b))
    # experiment.zero_ports: [port name prefix, ...]; every input port whose name starts with one of them is held at zero.
    zero_ids=np.array([i for i,p in enumerate(ports) if any(p.startswith(str(x)) for x in opt.get('zero_ports',[]))],int)
    def forward(u,*args,**kwargs):
        if len(zero_ids):
            u=np.array(u,copy=True);u[zero_ids]=0.
        stimulus=opt.get('sensory_pulse')
        if stimulus:
            tm=probe['samples']*.002
            if stimulus['start_s']<=tm<stimulus['start_s']+stimulus['duration_s']:
                u=np.array(u,copy=True);u[n.ports[stimulus['port']]]+=stimulus['amplitude_nA']
        if strict:
            u=np.array(u,copy=True);u[masked_inputs]=0.
            for muscle in MUSCLES:
                family=muscle.split('_')[0]
                stationary=opt.get('tonic_'+family+'_nA',opt.get('tonic_erector_nA',0.) if muscle.startswith('ercspn') else opt.get('tonic_oblique_nA',0.))
                walking=opt.get('walking_tonic_'+family+'_nA',stationary)
                command_level=float(np.clip(u[n.ports['DRIVE']]/2.5,0.,1.))
                u[n.ports['POST_'+muscle]]=stationary+command_level*(walking-stationary)
            c.gmax[stage1_cut]=0.;c.c.g_max_non[c.post[stage1_cut],c.pre[stage1_cut]]=0.
            c.c.i_b[iain_idx]=0.
            pp=[i for i,p in enumerate(ports)if p.startswith('IaIN_')]
            if pp:u[pp]=0.
        if opt.get('air_axis_feedback',0.) and cfg['stage']==2:
            # Stage 2 closes fitted PF loops using analog lateral-bending and axial-rotation inputs.
            m,d=n.live
            for label,dof in [('LUM_X','lumbar_bending'),('LUM_Y','lumbar_rotation')]:
                j=m.joint(dof);q=float(d.qpos[j.qposadr[0]]);v=float(d.qvel[j.dofadr[0]])
                demand=np.clip(-opt['air_axis_feedback']*q-opt.get('air_axis_damping',.3)*v,-3.,3.)
                for i,sign in enumerate((1.,-1.)):
                    u[n.ports['FUNC_'+label+'_mid_'+str(i)]]=max(0.,sign*demand)
        if cfg['stage']==2 and opt.get('air_tonic_bias',False):
            for mus in MUSCLES:
                port=n.ports['POST_'+mus]
                u[port]+=opt['tonic_erector_nA'] if mus.startswith('ercspn') else opt['tonic_oblique_nA']
        if cfg['stage']==2 and opt.get('air_release_mode',False):
            m,d=n.live;factor=float(np.clip((.95-float(d.time))/.55,0.,1.))
            if factor:
                j=m.joint('lumbar_extension');err=np.radians(opt.get('release_target_deg',-9.))-d.qpos[j.qposadr[0]];v=d.qvel[j.dofadr[0]]
                ext=np.clip(.05+15.*err-.5*v,0.,opt.get('release_cap',.50));flex=np.clip(-4.5*err+.5*v,0.,.5);obl=min(.50,.30*ext+flex)
                for mus in MUSCLES:
                    pp=n.ports['POST_'+mus];early=6.*(ext if mus.startswith('ercspn') else obl)
                    u[pp]=(1.-factor)*u[pp]+factor*early
        if opt.get('iain_off',False):
            c.gmax[iain_edge]=0.;c.c.g_max_non[c.post[iain_edge],c.pre[iain_edge]]=0.
            c.c.i_b[iain_idx]=0.
        if sens_on:
            sensory['u'].append(np.asarray(u,dtype=np.float32).copy());sensory['g'].append(np.asarray(c.gmax[watch],dtype=np.float32));sensory['t'].append(n.live[1].time)
        if delay_steps:
            p=c.pre[delay_id];dest=c.post[delay_id];v0=c.V
            pos=delay_counter[0]%delay_steps
            measured=v0[p].copy()
            delayed=delay_history[pos].copy() if delay_counter[0]>=delay_steps else measured.copy()
            delay_history[pos]=measured;delay_counter[0]+=1
            now=np.clip((measured-c.elo[delay_id])/c.erange[delay_id],0.,1.)
            old=np.clip((delayed-c.elo[delay_id])/c.erange[delay_id],0.,1.)
            correction=c.gmax[delay_id]*(old-now)*(c.reversal[delay_id]-v0[dest])
            basebias=c.c.i_b[dest].copy();np.add.at(c.c.i_b,dest,correction)
            try:vv=raw_forward(u,*args,**kwargs)
            finally:c.c.i_b[dest]=basebias
            n.delayed_axial_current=c.gmax[delay_id]*old*(c.reversal[delay_id]-c.last_voltage[dest])
        else:vv=raw_forward(u,*args,**kwargs)
        if sens_on:sensory['V'].append(c.V[nids].astype(np.float32))
        probe['samples']+=1
        if strict:
            probe['max_ia_contact_g_uS']=max(probe['max_ia_contact_g_uS'],float(np.max(c.gmax[stage1_cut])))
            probe['max_IaIN_membrane_mV']=max(probe['max_IaIN_membrane_mV'],float(np.max(np.abs(c.V[iain_idx]))))
            incoming_ext=c.i_app if c.input_onehot else c.c.input_connectivity[iain_idx]@u
            ii=incoming_ext[iain_idx] if c.input_onehot else incoming_ext
            probe['max_IaIN_input_u']=max(probe['max_IaIN_input_u'],float(np.max(np.abs(ii))))
            sens_ports=[i for i,p in enumerate(ports)if p.startswith(source_nodes)]
            probe['max_Stage1_sensor_input']=max(probe['max_Stage1_sensor_input'],float(np.max(np.abs(u[sens_ports]))))
        return vv
    c.forward=forward
    n.stage_audit=probe
    def step(u):
        if 'apply' not in holder:
            model,data=n.live
            holder['apply']=n.apply_weights
            mi=np.array([model.actuator(a).id for a in actnames])
            di=np.array([model.joint(AXES[d]).dofadr[0] for d in row])
            # Called AFTER all staged checkpoint and postural profiles have been installed.
            def apply(gate):
                holder['apply'](gate)
                moment=-data.actuator_moment[mi,di]
                c.gmax[rind]=rgain*(float(np.clip(gate,0.,1.)) if opt.get('gate_rhythm',False) and cfg['stage']!=3 else 0. if opt.get('gate_rhythm',False) else 1.)
                geometry=n.geometry_factor[out] if opt.get('geometry_fsa',False) else np.clip(directions*moment/neutral,0.,1.)
                c.gmax[out]=amplitudes*geometry
                c.gmax[lind]=lval*(float(np.clip(gate,0.,1.)) if opt.get('gate_legs',True) else 1.)
                c.gmax[sids[~sfix]]*=sfac[~sfix]
                c.gmax[sids[sfix]]=sbase*sfac[sfix]
                if hip and opt.get('hip_out',0.)>0.:
                    ix=n.geom_edges; valid=holder['hip_indices']
                    c.gmax[valid]=opt['hip_out']*n.geometry_factor[valid]
                c.c.g_max_non[c.post[rind],c.pre[rind]]=c.gmax[rind]
                c.c.g_max_non[c.post[out],c.pre[out]]=c.gmax[out]
                c.c.g_max_non[c.post[lind],c.pre[lind]]=c.gmax[lind]
                if hip and opt.get('hip_out',0.)>0.:
                    c.c.g_max_non[c.post[valid],c.pre[valid]]=c.gmax[valid]
            holder['hip_indices']=np.array([i for i in n.geom_edges if n.names[c.pre[i]].startswith('PF_FUNC_HIP_X_')],int)
            n.apply_weights=apply
        result=native(u)
        if hasattr(c,'last_voltage'):v=c.last_voltage
        else:v=c.V
        def currents(ix):return c.gmax[ix]*np.clip((v[c.pre[ix]]-c.elo[ix])/c.erange[ix],0.,1.)*(c.reversal[ix]-v[c.post[ix]])
        electrical['gout']=c.gmax[out].copy();electrical['Imn']=currents(out);electrical['Ipf']=currents(rind);electrical['V']=c.V[nids].copy()
        if reflex:
            electrical['reflex_current']=currents(reflex_watch)
            electrical['reflex_conductance']=c.gmax[reflex_watch].copy()
            electrical['reflex_voltage']=c.V[reflex_names].copy()
        if delay_steps:electrical['Ipf'][[b in PF[2:4]for a,b,g in rhythm]]=n.delayed_axial_current
        return result
    n.step=step;return n
C.build=build
st_idx={}
def observe(m,d,n,idx,t,dt,warmup):
    if warmup or 'V' not in electrical:return
    if not st_idx:
        mujoco.mj_saveModel(m,str(CASE.parent/'model.mjb'),None)
        st_idx.update(act=np.array([m.actuator(x).id for x in MUSCLES]),qd=np.array([m.joint(x).dofadr[0] for x in AXES]),qa=np.array([m.joint(x).qposadr[0]for x in AXES]))
    ai=st_idx['act'];qd=st_idx['qd']
    for key,val in dict(t=t+dt,qpos=d.qpos,qvel=d.qvel,act=d.act,ctrl=d.ctrl,force=d.actuator_force,
                        passive=d.qfrc_passive,applied=d.qfrc_applied,
                        trunk_torque=d.actuator_force[ai,None]*d.actuator_moment[np.ix_(ai,qd)],
                        lumbar_angles=d.qpos[st_idx['qa']],**electrical).items():
        accumulated.setdefault(key,[]).append(np.array(val,dtype=np.float32))
R.VERIFICATION_POST_PHYSICS=observe
RIG=opt.get('rig') or {}
if RIG:
    _harness=R.apply_harness
    def rig_harness(*args,**kwargs):
        m=_harness(*args,**kwargs)
        def js(name,k=None,c=None,ref=None):
            j=m.joint(name)
            if k is not None:m.jnt_stiffness[j.id]=float(k)
            if c is not None:m.dof_damping[j.dofadr[0]]=float(c)
            if ref is not None:m.qpos_spring[j.qposadr[0]]=float(ref)
            design_rig[name]=[float(m.jnt_stiffness[j.id]),float(m.dof_damping[j.dofadr[0]]),float(m.qpos_spring[j.qposadr[0]])]
        js('pelvis_tx',k=RIG.get('harness'),c=RIG.get('tether_damping'),ref=RIG.get('tether_ref'))
        js('pelvis_ty',k=RIG.get('vertical_stiffness'),c=RIG.get('vertical_damping'))
        js('pelvis_tz',k=RIG.get('lateral_stiffness'),c=RIG.get('lateral_damping'))
        if 'pelvis_rot_scale' in RIG:
            rs=float(RIG['pelvis_rot_scale'])
            for name in ('pelvis_tilt','pelvis_list','pelvis_rotation'):
                j=m.joint(name);m.jnt_stiffness[j.id]*=rs;m.dof_damping[j.dofadr[0]]*=rs**.5
                design_rig[name]=[float(m.jnt_stiffness[j.id]),float(m.dof_damping[j.dofadr[0]]),float(m.qpos_spring[j.qposadr[0]])]
        for name in ('pelvis_tilt','pelvis_list','pelvis_rotation','lumbar_extension','lumbar_bending','lumbar_rotation','hip_rotation_r','hip_rotation_l'):
            if name+'_stiffness' in RIG or name+'_damping' in RIG:js(name,k=RIG.get(name+'_stiffness'),c=RIG.get(name+'_damping'))
        return m
    R.apply_harness=rig_harness
# Reuse the archived sagittal rule with the same six POST inputs, passive spring scale, and force law.
trunk=Path('D:/temp/zcode_dissertation_review/session_20261122/scripts/trunk_eval.py')
phys=H/'physical_eval.py'; src=phys.read_text(encoding='utf8')
old='        j=m.joint(name);m.jnt_stiffness[j.id]+=restriction*800.;m.dof_damping[j.dofadr[0]]+=restriction*40.'
new="""        local_restriction=restriction*(cfg['experiment'].get('lumbar_restraint_scale',1.) if name.startswith('lumbar_') else cfg['experiment'].get('hip_restraint_scale',1.) if name.startswith('hip_') else 1.)
        j=m.joint(name)
        if name in ('lumbar_bending','lumbar_rotation'):m.jnt_stiffness[j.id]*=cfg['experiment'].get('native_lumbar_stiffness_scale',1.)
        m.jnt_stiffness[j.id]+=local_restriction*800.;m.dof_damping[j.dofadr[0]]+=local_restriction*40."""
assert src.count(old)==1;src=src.replace(old,new)
rule=opt['sagittal_posture']
sys.argv=[str(trunk),str(CASE),json.dumps(rule)]
import runpy
def launch(p,run_name):
    assert Path(p)==phys
    exec(compile(src,str(phys),'exec'),dict(__name__='__main__',__file__=str(phys)))
native_run=runpy.run_path;runpy.run_path=launch
try:
    exec(compile(trunk.read_text(encoding='utf8'),str(trunk),'exec'),dict(__name__='__main__',__file__=str(trunk)))
finally:
    runpy.run_path=native_run
    CASE.with_suffix('.rig.json').write_text(json.dumps(dict(rig=design_rig,options=RIG),indent=1))
    if accumulated:
        np.savez_compressed(CASE.with_suffix('.aligned.npz'),**accumulated,cells=cells,muscles=MUSCLES,axes=AXES)
    if sensory['u']:
        np.savez_compressed(CASE.with_suffix('.sensory.npz'),**sensory,**sensory_meta)
    if net_ref and hasattr(net_ref[0],'stage_audit'):
        CASE.with_suffix('.stage_audit.json').write_text(json.dumps(net_ref[0].stage_audit,indent=2))
