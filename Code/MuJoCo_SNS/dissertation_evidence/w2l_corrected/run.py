from timing import *
import xml.etree.ElementTree as ET
sys.path.append(str(here.parent/'wiring'))
import sensor_variant as sensor
static=Path('D:/temp/zcode_pass_20261212/li_statics_w2l_li_r2')
RES=json.loads((static/'results.json').read_text())
TAB=json.loads((here/'w2l_li_muscles.json').read_text())['muscles']
T1={r['muscle']:r for r in csv.DictReader((static/'tables/T1_muscles.csv').open())}
Q=list(RES['reference_q_deg'])
names=[r['name'] for r in TAB]
coil=np.array([Q.index('_'.join(n.split('_')[:2])) for n in names])
start=np.radians(list(RES['reference_q_deg'].values()))
sole=[k+'_'+s for s in 'LR' for k in ('foot','toe')]
pads=[z+'_contact' for z in sole]
runs=here/'runs';runs.mkdir(exist_ok=True)
def build(air):
    root=ET.fromstring((here/'w2l_li.xml').read_text())
    for g in root.findall('.//worldbody//geom'):
        name=g.get('name','')
        ct=str(1 if '_L' in name else 2 if '_R' in name else 3)
        for k in ('contype','conaffinity'):g.set(k,ct)
    def compile_body():
        m=mujoco.MjModel.from_xml_string(ET.tostring(root,encoding='unicode'))
        assert m.opt.timestep==DT and m.opt.integrator==mujoco.mjtIntegrator.mjINT_IMPLICITFAST
        d=mujoco.MjData(m)
        assert all(m.joint(k).qposadr[0]==m.nq-8+i for i,k in enumerate(Q))
        d.qpos[-8:]=start
        return m,d
    m,d=compile_body()
    d.qpos[:7]=[0,-np.mean(RES['body']['ankle_lateral_m']),0,2**-.5,2**-.5,0,0]
    mujoco.mj_forward(m,d)
    d.qpos[2]=.001-min(d.geom(k).xpos[2]-abs(d.geom(k).xmat.reshape(3,3)[2])@m.geom(k).size for k in sole+pads)
    if air:
        # A root rigidly welded to world loses MuJoCo parent-child collision filtering.
        # Keep the same parent-child collision rules as the free-root model.
        contact=ET.SubElement(root,'contact')
        for side in 'LR':ET.SubElement(contact,'exclude',body1='Root',body2='femur_'+side)
        root.remove(root.find('keyframe'))
        body=root.find('.//body[@name="Root"]')
        body.remove(body.find('freejoint'))
        body.set("pos",' '.join(str(x) for x in d.qpos[:3]+[0,0,.30]))
        body.set("quat",'0.7071067811865476 0.7071067811865476 0 0')
        m,d=compile_body()
    file=here/('air_filtered.xml' if air else 'ground.xml')
    raw=ET.tostring(root,encoding='unicode')
    if not file.exists():file.write_text(raw)
    assert file.read_text()==raw
    mujoco.mj_forward(m,d)
    return m,d
def pose(mu,frac=1.,support=0.):
    # Constant-voltage double-support inverse solved per leg at the reference pose.
    F=np.zeros(12)
    for j,k in enumerate(Q):
        if k.startswith('toe'):continue
        need=RES['reference_double'][k]['need']*(1-support)
        ex=names.index(k+'_stance');fl=names.index(k+'_swing')
        cap=lambda k:abs(float(T1[names[k]]['torque_full_drive_Nm']))
        tau=min(frac*cap(fl),max(0,frac*cap(ex)-need))
        for i,moment in [(fl,tau),(ex,tau+need)]:F[i]=moment/abs(float(T1[names[i]]['moment_arm_m']))
    L=np.array([float(T1[n]['length_at_standing_m']) for n in names])
    return volts(mu,L,F)
def volts(mu,L,F):
    TL=np.maximum(1e-6,1-((L-mu.L0)/mu.Lw)**2)
    A=((1+mu.Kpe/mu.Kse)*F-mu.Kpe*(L-mu.L0))/TL
    a=np.clip((A-mu.d)/mu.b,1e-10,1-1e-10)
    return np.clip(mu.a+np.log(a/(1-a))/mu.c,-.15,0.)
def run(tag,stage,dur=8.,tau=.25,te=3.,tf=4.,gains=None,scales=(1.,1.,1.),ct=4.,support=0.,hom=True,pert=None,post=1.,balance=0.,guide=None,blend=1.,block=None,normalize=None,rear=True,heel=True,toe=True):
    config=locals().copy()
    p=runs/tag
    if p.with_suffix('.json').exists():
        saved=json.loads(p.with_suffix('.json').read_text())
        assert json.loads(json.dumps(config))==dict({'normalize':None},**saved['settings'])
        return saved
    assert stage in range(1,6) and (stage==4 or support==0) and 0<=support<1 and (stage==4 or guide is None)
    t0=time.time()
    air=stage<3
    m,d=build(air)
    body=m.body('Root').id
    ground=m.geom('ground').id
    pp={m.geom(k).id:i%4 for i,k in enumerate(sole+pads)}
    footboxes=[m.geom('foot_'+s).id for s in 'LR']
    mass=m.body_mass.sum(); W=mass*9.8
    X,Y,Z=d.xpos[body]
    xcom0=d.subtree_com[body,0]
    xankle0=np.mean([d.joint('ankle_'+s).xanchor[0] for s in 'LR'])
    mu=AnimatlabMuscles(m,TAB)
    n=circuit(tau,**(gains or {}));c=n.compiled
    cell=sorted(n.idx,key=n.idx.get)
    mid=[n.idx[n.muscle_outputs[r['label']]] for r in TAB]
    gid=np.nonzero(c.g_ion)[1]
    assert np.allclose(c.tau_max_b[0,gid],tau)
    assert [names[i] for i in range(12)]==mu.names
    ports=[n.idx[z] for z in sensor.NAMES]
    rec=sensor.Receptors(DT,hom)
    mask=np.where(sensor.maskIa,scales[0],np.where(sensor.maskII,scales[1],scales[2] if stage>=4 else 0.))
    if normalize:
        mask=np.array([x*normalize.get(s[2:],1.) for x,s in zip(mask,sensor.NAMES)])
    u,kick=drive(n,te,tf)
    contact=[n.input_index(s+' '+k+' contact') for s in 'LR' for k in ('heel','toe')]
    rest=c.i_b.copy()
    base=pose(mu,post,support)
    ai=(base-mu.a)*mu.c
    a0=1/(1+np.exp(-ai))
    if block:
        for name in block:
            c.g_max_non[:,n.idx[name]]=0
    dt=DT
    steps=round(dur/dt)
    trace={k:np.zeros((steps,j)) for k,j in {'q':8,'v':8,'V':len(n.idx),'gate':4,'force':12,'vm':12,'L':12,'arm':12,'sense':len(sensor.NAMES),'root':3,'pitch_roll_yaw':3,'load':4,'contact_input':4,'guide':6,'torque':8,'com':3,'zfoot':4,'extra':1}.items()}
    end='completed'
    res=np.zeros(6); loads=np.zeros(4)
    twist=np.zeros(6); zeros=np.zeros(12)
    com_prev=xcom0-xankle0;com_rate=0
    if pert and pert[0]!='push':
        ji=m.joint(pert[0]).dofadr[0]
    if guide:
        gz,cz,gp,cp=guide
    signals=np.zeros(4)
    for i in range(steps):
        t=i*dt
        mujoco.mj_fwdPosition(m,d)
        R=d.xmat[body].reshape(3,3)
        pitch=math.atan2(R[0,1],R[2,1])
        roll=-math.atan2(R[1,1],R[2,1])
        yaw=math.atan2(R[1,0],R[0,0])
        d.xfrc_applied[:]=0;d.qfrc_applied[:]=0
        root=d.xpos[body]
        if not air:
            w=R@d.qvel[3:6]
            force=d.xfrc_applied[body]
            force[1]=-2000*(root[1]-Y)-2*math.sqrt(2000*mass)*d.qvel[1]
            force[3]=-200*roll-2*math.sqrt(200*1.5)*w[0]
            force[5]=-200*yaw-2*math.sqrt(200*1.5)*w[2]
            force[2]=support*W
            if guide:
                force[2]=max(0.,min(.985*W,force[2]-gz*(root[2]-Z)-cz*d.qvel[2]))
                force[4]=-gp*pitch-cp*w[1]
        if pert and pert[1]<=t<pert[2]:
            if pert[0]=='push':force[0]+=pert[3]*W
            else:d.qfrc_applied[ji]=pert[3]
        L=d.ten_length[mu.ten]
        arm=d.actuator_moment[mu.act,m.nv-8+coil]
        sig=trace['sense'][i]
        if stage!=3:
            if i in (0,5):u[kick]=10 if i==0 else 0
            if stage!=1:
                sig[:]=mask*rec.vector(L,zeros if mu.Lprev is None else (L-mu.Lprev)/dt,mu.T)
                c.i_b[ports]=rest[ports]+sig
            if stage>=4:
                u[contact]=ct*np.minimum(signals/50,1)*[heel,toe,heel,toe]
                trace['contact_input'][i]=u[contact]
            V=n.step(u)
            trace['V'][i]=V
            trace['gate'][i]=c.b_gate[0,gid]
            vm=-.07+.008*np.clip(V[mid],0,5)
            if blend!=1:vm=(1-blend)*base+blend*vm
        else:
            vm=base
            if balance:
                com=d.subtree_com[body,0]-.5*(d.joint('ankle_L').xanchor[0]+d.joint('ankle_R').xanchor[0])
                com_rate=.95*com_rate+.05*(com-com_prev)/dt;com_prev=com
                error=d.qpos[-8:]-start
                delta=-np.tile([180,160,0,0],2)*error-np.tile([15,14,1,0],2)*d.qvel[-8:]
                delta[[2,6]]=-balance*W*.5*(com-xcom0+xankle0+.26*com_rate)
                f=mu.b*a0+.5*delta[coil]/arm
                a=np.clip(f/mu.b,.00001,.99999)
                vm=np.clip(mu.a+np.log(a/(1-a))/mu.c,-.15,0)
        T=mu.apply(d,vm,dt)
        tup=dict(q=d.qpos[-8:],v=d.qvel[-8:],force=T,vm=vm,L=L,arm=arm,root=root,pitch_roll_yaw=(pitch,roll,yaw),guide=d.xfrc_applied[body],torque=d.qfrc_applied[-8:],com=d.subtree_com[body])
        for k,v in tup.items():trace[k][i]=v
        trace['zfoot'][i]=[d.geom(k).xpos[2] for k in pads]
        mujoco.mj_step(m,d)
        loads[:]=0; signals[:]=0
        for j in range(d.ncon):
            a,b=d.contact[j].geom1,d.contact[j].geom2
            if ground not in (a,b):continue
            if air:raise RuntimeError("Unexpected contact in air")
            mujoco.mj_contactForce(m,d,j,res)
            other=a if b==ground else b
            if other in pp:
                loads[pp[other]]+=res[0]
                if rear and other in footboxes:
                    local_x=(d.contact[j].pos-d.geom_xpos[other])@d.geom_xmat[other].reshape(3,3)[:,0]
                    if local_x>0:continue
                signals[pp[other]]+=res[0]
            else:trace['extra'][i]=res[0]
        trace['load'][i]=loads
        if not np.isfinite(d.qpos).all() or not np.isfinite(T).all() or not np.isfinite(trace['V'][i]).all() or np.any(d.warning.number>0) or abs(d.time-t-dt)>1e-6:
            end='invalid';break
        if not air:
            if root[2]<Z-.1 or root[2]<.6:end='drop';break
            if abs(pitch)>math.radians(35):end='pitch';break
    count=i+1
    tr={k:v[:count] for k,v in trace.items()}
    np.savez(p,**tr,cell=cell,muscles=names,joints=Q,sensors=sensor.NAMES,mn=mid,gates=gid,dt=dt)
    window=slice(min(1000,count//2),None)
    q=np.degrees(tr['q'][window])
    bounds=np.degrees(m.jnt_range[-8:])
    over=(np.maximum(np.maximum(q-bounds[:,1],bounds[:,0]-q),0)*m.jnt_limited[-8:]).max(axis=0)
    rr=score(tr['V'],cell) if stage!=3 and count>=2500 else {}
    saved=dict(settings=config,wall_s=time.time()-t0,completed_s=count*dt,reason=end,timing=rr,mass_kg=mass,W=W,rom_deg=np.ptp(q,axis=0).tolist(),over_deg=over.tolist(),pitch_deg=np.degrees(abs(tr['pitch_roll_yaw'][:,0]).max()),dx=tr['root'][-1,0]-X,dz=tr['root'][-1,2]-Z,meanloads=(tr['load'][window].mean(0)/W).tolist(),other_max=float(tr['extra'].max()),mean_support=tr['guide'][window,2].mean()/W)
    p.with_suffix('.json').write_text(json.dumps(saved,indent=2))
    check(f'{tag} stage {stage}, {count*dt:.3f} s, {end}, {saved["wall_s"]:.2f} s wall')
    print(tag,stage,end,round(count*dt,3),round(saved['wall_s'],2),np.round(saved['rom_deg'][:3],2),round(saved['pitch_deg'],1),round(saved['dx'],2),round(saved['mean_support'],3),round(rr.get('period',0),4),flush=True)
    return saved
if __name__=='__main__':
    s=json.loads((here/'stage1.json').read_text())
    for k in sys.argv[1:]:
        if k.startswith('verify_'):
            original=k[7:];cfg=json.loads((runs/(original+'.json')).read_text())['settings']
            cfg['tag']=k
            run(**cfg)
            with np.load(runs/(k+'.npz')) as a,np.load(runs/(original+'.npz')) as b:
                matches=all(np.array_equal(a[j],b[j]) for j in a.files)
            check(f'{k} arrays identical to {original} = {matches}')
            print('repeat',matches);assert matches
        elif k=='default':run(k,1)
        elif k=='open':run(k,1,**s)
        elif k=='adapt':run(k,2,**s)
        elif k=='stand':run(k,3,dur=20)
        elif k=='half':run(k,3,post=.5,balance=1.8)






