"""Independent directed circuit check, no simulation or modification of model files.
Usage: D:/Anaconda/envs/myo/python.exe -B audit_cross.py [run names ...].
The old controller is reconstructed from ../variant/synapses.csv. New run settings
are taken from runs/<name>.json. The first run is used for the exported comparison.
"""
from pathlib import Path
import sys, csv, json, math
import numpy as np
P=Path(__file__).resolve().parent
sys.path[:0]=[str(P),str(P.parent/'wiring')]
import base as B
import sensor_variant as S
def get(f):return json.loads(f.read_text(encoding='utf8'))
def read(f):
    with f.open(encoding='utf8') as h:return list(csv.DictReader(h))
def save(filename,rows):
    with (P/filename).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def required():
    needs={}
    def route(group,src,dst,sign='+',cross=False):
        a,b=side+' '+src,(other if cross else side)+' '+dst
        assert (a,b) not in needs
        needs[a,b]=(group,sign)
    for side,other in (('L','R'),('R','L')):
        for layer in ('RG','Hip PF','Knee PF'):
            for own,opp in (('ext','flx'),('flx','ext')):
                hc=layer+' '+own
                route('local HC pair',hc,hc+' IN')
                route('local HC pair',hc+' IN',layer+' '+opp,'-')
            route('hip flexor Ia','Hip flx Ia IN',layer+' ext IN','-')
            route('hip flexor II','Hip flx II',layer+' ext IN','-')
            route('hip extensor II','Hip ext II',layer+' flx IN','-')
            route('ankle extensor Ib','Ank ext Ib',layer+' ext IN')
        for own,opp in (('ext','flx'),('flx','ext')):
            route('retained RG excitation','RG '+own,'RG '+opp)
            route('commissural','RG '+own,own+' CIN')
            if own=='ext':
                route('commissural','ext CIN','RG ext IN','+',True)
            else:
                route('commissural','flx CIN','RG flx','-',True)
            for pf in ('Hip PF','Knee PF'):
                route('RG to PF','RG '+own,pf+' '+own)
            for j in ('Hip','Knee','Ank'):
                pf=('Hip' if j=='Hip' else 'Knee')+' PF '+own
                mn=j+' MN '+own
                opposite=j+' MN '+opp
                ia=j+' '+own+' Ia'
                route('PF to motor',pf,mn)
                route('PF to Ia interneuron',pf,ia)
                route('joint Ia',ia+' IN',ia)
                route('joint Ia',ia,opposite,'-')
                route('joint Ia',ia,j+' '+opp+' Ia','-')
                route('joint Ib',j+' '+own+' Ib',mn)
                route('Renshaw',mn,mn+' RE')
                route('Renshaw',mn+' RE',mn,'-')
                route('Renshaw',mn+' RE',opposite+' RE','-')
                route('Renshaw',mn+' RE',ia,'-')
        route('heel','heel contact','heel Ib IN')
        route('heel and Ib convergence','Ank ext Ib','heel Ib IN')
        for target in ('RG ext','Hip PF ext','Knee PF ext','Hip MN ext','Knee MN ext','Ank MN ext'):
            route('heel relay','heel Ib IN',target)
        route('heel relay','heel Ib IN','RG flx','-',True)
        route('toe','toe contact','Ank MN ext')
    assert len(needs)==208
    return needs
expected=required()
def matrix(net):
    lab=sorted(net.idx,key=net.idx.get)
    c=net.compiled
    return {(lab[j],lab[i]):tuple(float(x[i,j]) for x in (c.g_max_non,c.del_e,c.e_lo,c.e_hi)) for i,j in zip(*np.nonzero(c.g_max_non))}
def check(net):
    current=matrix(net)
    assert len(net.idx)==100
    assert set(current)==set(expected),(set(current)-set(expected),set(expected)-set(current))
    for (src,dst),(g,e,lo,hi) in current.items():
        group,sign=expected[src,dst]
        assert g>0 and (e,lo,hi)==(8. if sign=='+' else -5.,0.,5.),(src,dst,g,e,lo,hi)
        other='L' if src[0]=='R' else 'R'
        assert (g,e,lo,hi)==current[other+src[1:],('L' if dst[0]=='R' else 'R')+dst[1:]]
    return current
def csvcheck(current,prefix):
    f=P/(prefix+'synapses.csv')
    if not f.exists():return 'not supplied'
    rows=read(f)
    actual={(r['source'],r['destination']):tuple(float(r[k]) for k in ('conductance_uS','reversal_mV','threshold_mV','saturation_mV')) for r in rows}
    assert len(rows)==len(actual)
    differences=sorted([pair for pair in set(current)|set(actual) if current.get(pair)!=actual.get(pair)])
    print(f.name,'differing exported entries',len(differences))
    return differences
def compare(net,prefix):
    current=check(net)
    old={(r['source'],r['destination']):tuple(float(r[k]) for k in ('conductance_uS','reversal_mV','threshold_mV','saturation_mV')) for r in read(P.parent/'variant/synapses.csv')}
    assert len(old)==208
    for side,other in (('L','R'),('R','L')):
        assert current[side+' RG ext',side+' ext CIN']==(1.,8.,0.,5.)
        assert current[side+' ext CIN',other+' RG ext IN']==(.08,8.,0.,5.)
        assert (side+' ext CIN',other+' RG ext') not in current
        assert current[other+' RG ext IN',other+' RG flx']==(4.,-5.,0.,5.)
    rows=[]
    for pair in sorted(set(current)|set(old)):
        o,n=old.get(pair),current.get(pair)
        kind='added' if not o else 'removed' if not n else 'unchanged' if o==n else 'changed'
        rows.append(dict(group=expected.get(pair,('retired',''))[0],source=pair[0],destination=pair[1],status=kind,
                         previous_uS=o[0] if o else '',previous_E_mV=o[1] if o else '',new_uS=n[0] if n else '',new_E_mV=n[1] if n else ''))
    save(prefix+'wiring_changes.csv',rows)
    print('connections',len(current),{k:sum(r['status']==k for r in rows) for k in ['added','removed','changed','unchanged']})
    return csvcheck(current,prefix)

def compare_fit(baseline,after,tag):
    assert baseline.keys()==after.keys()
    result=[]
    for (src,dst),params in after.items():
        prev=baseline[src,dst]
        if prev!=params:
            result.append(dict(run=tag,source=src,target=dst,previous_uS=prev[0],fitted_uS=params[0],
                               previous_reversal_mV=prev[1],fitted_reversal_mV=params[1]))
    return result

def folder(tag):
    return next(p for p in (P/'runs',P/'search') if (p/(tag+'.json')).exists())
def reference(z):
    if z['stage']==5 and get(folder(z['tag'])/(z['tag']+'.json')).get('planar'):
        return 'plane5'
    if z['stage']==5 and z['tag'].startswith('long_free_'):
        return 'fit_stage5'
    return {1:'same_tune_3',2:'same_stage2',4:'same_full' if z['support'] else 'same_zero_bias',5:'same_stage5'}[z['stage']]
def compare_params(z,tag):
    prior=get(P/'runs'/(reference(z)+'.json'))['settings']
    def unwrap(record):
        for key,val in record.items():
            if isinstance(val,dict):
                if key=='gains':
                    from variant import DEFAULT
                    val={**B.BW.W2L_GAINS,**DEFAULT,**val}
                for field,u in val.items():yield key+'.'+field,u
            elif isinstance(val,list):
                for j,u in enumerate(val):yield key+str(j),u
            else:yield key,val
    before=dict(unwrap(prior));after=dict(unwrap(z))
    return [dict(run=tag,reference=reference(z),field=k,initial=before.get(k),new=after.get(k)) for k in sorted(set(before)|set(after)) if k!='tag' and before.get(k)!=after.get(k)]

def check_receptors(x,z):
    # Recover recording channels by physical name, independently from adapter indices.
    L,V,T=x['L'],x['sense'],x['force']
    names=list(x['muscles'])
    assert list(x['sensors'])==S.NAMES
    if z['stage']==1:
        assert np.max(np.abs(V))==0
        return 0.
    assert z['hom']
    dt=float(x['dt'])
    errors=[]
    for k,r in enumerate(S.ROWS):
        side,j,phase=r['dst'].split()[:3]
        muscle={'Ank':'ankle','Knee':'knee','Hip':'hip'}[j]+'_'+side+'_'+('swing' if phase=='flx' else 'stance')
        i=names.index(muscle)
        if r['kind']=='Tension':
            values=np.r_[0.,T[:-1,i]]
            scale=z['scales'][2] if z['stage']>=4 else 0.
        else:
            length=L[:,i]
            velocity=np.r_[0.,np.diff(length)/dt]
            y=r['top']/(1.+math.exp(r['slope']*(r['vm0']+.15)))+r['bias']
            active=max(0.,y)*np.maximum(0,1-((length-r['rest'])/r['width'])**2)
            dcoef=dt*r['kse']/r['damp']
            excitation=r['kpe']*(length-r['rest'])+velocity*r['damp']
            F=np.zeros(len(L))
            old=0.
            for t in range(len(L)):
                old+=dcoef*(excitation[t]-(1+r['kpe']/r['kse'])*old+active[t])
                F[t]=old
            tendon=(1-r['rho']*.01)*r['rest']+np.clip(F,0,r['tmax'])/r['kse']
            fiber=np.maximum(length-tendon,r['floor']*.01*r['rest'])
            if r['kind']=='Ia':
                values=(length-fiber)*r['ia']
                scale=z['scales'][0]
            else:
                values=fiber*r['ii']
                scale=z['scales'][1]
        scale*=(z.get('normalize') or {}).get(r['dst'][2:],1)
        errors.append(float(np.max(np.abs(scale*(r['scale']*values+r['offset'])-V[:,k]))))
    assert max(errors)<1e-10,(S.NAMES[np.argmax(errors)],max(errors))
    return max(errors)

def check_motors(x,z):
    # Reconstruct each actuator drive from the physically named joint and action.
    names=[]
    for muscle in x['muscles']:
        joint,side,action=muscle.split('_')
        j={'hip':'Hip','knee':'Knee','ankle':'Ank'}[joint]
        phase={'swing':'flx','stance':'ext'}[action]
        names.append(f'{side} {j} MN {phase}')
    assert len(set(names))==12
    assert names==list(x['cell'][x['mn']])
    assert z['blend']==1.
    volts=-.070+.008*np.clip(x['V'][:,x['mn']],0.,5.)
    err=float(np.max(np.abs(x['vm']-volts)))
    assert err<1e-12
    # Recover internal tension from recorded length and stimulus only.
    # Applied tension is limited, while the internal value retains its history.
    from scipy.signal import lfilter
    muscles={m['name']:m for m in get(P/'w2l_li_muscles.json')['muscles']}
    dt=float(x['dt'])
    maximum=0.
    for j,key in enumerate(x['muscles']):
        m=muscles[key]
        k,p,b=m['Kse'],m['Kpe'],m['B']
        r=x['L'][:,j]-m['L0']
        v=np.diff(x['L'][:,j],prepend=x['L'][0,j])/dt
        gain=m['sigmoid_b']/(1+np.exp(m['sigmoid_c']*(m['sigmoid_a']-volts[:,j])))+m['sigmoid_d']
        rhs=p*r+b*v+gain*np.maximum(0.,1.-(r/m['Lwidth'])**2)
        internal=lfilter([dt*k/b],[1.,dt*(k+p)/b-1.],rhs)
        force=np.clip(internal,0.,m['Tmax'])
        maximum=max(maximum,float(np.max(np.abs(force-x['force'][:,j]))))
    assert maximum<1e-8,maximum
    return err,maximum

def motor_table(x,trim,tag):
    for j,label in enumerate(x['cell'][x['mn']]):
        v=x['V'][:,x['mn'][j]]
        t=np.flatnonzero((v[trim:]>2.)&(v[trim-1:-1]<=2.))
        force=x['force'][trim:,j]
        yield dict(run=tag,neuron=label,muscle=x['muscles'][j],
                   min_mV=v[trim:].min(),max_mV=v[trim:].max(),
                   crossings_2mV=len(t),mean_interval_s=np.diff(t).mean()*float(x['dt']) if len(t)>1 else '',
                   min_stimulus_mV=1000*x['vm'][trim:,j].min(),max_stimulus_mV=1000*x['vm'][trim:,j].max(),
                   min_tension_N=force.min(),max_tension_N=force.max())

def traced(tag,do_export=False):
    opts=get(folder(tag)/f'{tag}.json')
    z=opts['settings']
    with np.load(folder(tag)/f'{tag}.npz') as d:x={k:d[k] for k in d.files}
    assert z.get('block') is None
    net=B.circuit(z['tau'],**(z.get('gains') or {}))
    independent=check(net)
    differences=compare(net,'') if do_export else None
    if tag.startswith('same_'):
        prior=get(P.parent/'variant/runs'/(tag[5:]+'.json'))['settings']
        assert dict(prior,tag=tag)==z
    assert sorted(net.idx,key=net.idx.get)==list(x['cell'])
    dt=float(x['dt'])
    assert dt==.002
    c=net.compiled
    errors=[]
    err=check_receptors(x,z)
    motor_error,force_error=check_motors(x,z)
    if z['stage']==5 and not z.get('pert'):
        assert not np.any(x['guide'][:,[0,2,4]])
        if opts.get('planar'):assert not np.any(x['guide'])
    n=len(x['V'])
    cols=['L heel','L toe','R heel','R toe']
    pt=[net.input_index(s+' contact') for s in cols]
    if z['stage']>=4:
        aggregate=np.vstack([np.zeros(4),np.minimum(x['load'][:-1,:]/50.,1.)*z['ct']])*[z['heel'],z['toe'],z['heel'],z['toe']]
        assert np.max(np.abs(x['contact_input'][:,1::2]-aggregate[:,1::2]))<1e-10
        assert np.all(x['contact_input']>=0) and np.all(x['contact_input']-aggregate<1e-10)
    else:
        aggregate=np.zeros((n,4))
        assert np.max(np.abs(x['contact_input']))==0
    ports=[net.idx[k] for k in S.NAMES]
    u,kick=B.drive(net,z['te'],z['tf'])
    # Evaluate current-balance residuals directly on recorded rows.
    # No model step is made. Each row uses its own recorded history.
    V=x['V']
    prev=V[:-1]
    indices=np.nonzero(c.g_ion)[1]
    assert len(indices)==4 and np.all(c.pow_a[0,indices]==1) and np.all(c.pow_b[0,indices]==1)
    total=np.zeros_like(prev)
    total[:]=c.i_b-c.g_m*(prev-c.V_rest)
    total[:,ports]+=x['sense'][1:]
    for col,name in enumerate(net.inputs):
        current=x['contact_input'][1:,pt.index(col)] if col in pt else np.full(n-1,u[col])
        if col in kick:current[:4]=10.
        for j in np.flatnonzero(c.input_connectivity[:,col]):
            total[:,j]+=current*c.input_connectivity[j,col]
    def gate(key):
        param=lambda k:getattr(c,k+'_'+key)[0,indices]
        return 1./(1.+param('k')*np.exp(param('slope')*(param('e')-prev[:,indices])))
    a,b=gate('a'),gate('b')
    prior=x['gate'][:-1]
    h=prior+dt*(b-prior)/c.tau_max_b[0,indices]
    gate_error=float(np.max(np.abs(h-x['gate'][1:])))
    assert gate_error<1e-11,gate_error
    total[:,indices]+=c.g_ion[0,indices]*a*h*(c.e_ion[0,indices]-prev[:,indices])
    for (src,dst),(g,e,lo,hi) in independent.items():
        src=net.idx[src];dst=net.idx[dst]
        total[:,dst]+=g*np.clip((prev[:,src]-lo)/(hi-lo),0.,1.)*(e-prev[:,dst])
    residual=V[1:]-prev-dt*total/c.c_m
    max_mv=float(np.max(np.abs(residual)))
    assert max_mv<1e-10,(tag,max_mv,np.unravel_index(np.argmax(abs(residual)),residual.shape))
    trim=1000 if n>1000 else 1
    pre=x['V'][trim-1:-1]
    currents=[]
    for pair,(g,e,lo,hi) in independent.items():
        a,b=pair
        u1=pre[:,net.idx[a]]
        u2=pre[:,net.idx[b]]
        geff=g*np.clip((u1-lo)/(hi-lo),0.,1.)
        I=geff*(e-u2)
        currents.append(dict(run=tag,group=expected[pair][0],source=a,target=b,sign=expected[pair][1],maximum_uS=g,reversal_mV=e,active_min_uS=geff.min(),active_max_uS=geff.max(),I_min_nA=I.min(),I_max_nA=I.max(),I_rms_nA=math.sqrt(float(np.mean(I**2))),samples_nonzero=np.count_nonzero(I),samples_opposite=np.count_nonzero(e*I<0.),samples_at_max=np.count_nonzero(geff>=g),sample_count=len(I)))
    signals=[]
    for labels,values in ((S.NAMES,x['sense']),(cols,x['contact_input'])):
        for j,name in enumerate(labels):
            v=values[trim:,j]
            signals.append(dict(run=tag,input=name,min_nA=v.min(),max_nA=v.max(),nonzero_count=np.count_nonzero(v),total=len(v)))
    delta=np.abs(x['contact_input'][trim:]-aggregate[trim:])>1e-10
    checks=dict(run=tag,stage=z['stage'],samples=n,window_start_s=trim*dt,window_end_s=n*dt,
                max_receptor_error_nA=err,max_neural_update_error_mV=max_mv,neural_samples=n-1,max_gate_error=gate_error,
                planar=opts.get('planar',False),max_actuator_voltage_error_V=motor_error,max_tension_error_N=force_error,
                max_abs_external_forces_N_and_torques_Nm=np.max(np.abs(x['guide']),axis=0).tolist(),
                samples_rear_filter_changed_contact=delta.sum(axis=0).tolist(),csv_differences=differences)
    print(tag,checks)
    return currents,signals,checks,independent,compare_params(z,tag),list(motor_table(x,trim,tag))
if __name__=='__main__' and sys.argv[1:]:
    allrows=[];allinputs=[];results=[];parameters=[];strengths=[];matrices={};motors=[]
    assert sys.argv[1]=='same_full'
    for i,tag in enumerate(sys.argv[1:]):
        currents,signals,checks,compiled,params,motor=traced(tag,i==0)
        motors.extend(motor)
        matrices[tag]=compiled
        z=get(folder(tag)/(tag+'.json'))['settings']
        if reference(z) not in matrices:
            prior=get(P/'runs'/(reference(z)+'.json'))['settings']
            matrices[reference(z)]=check(B.circuit(prior['tau'],**prior['gains']))
        strengths.extend(compare_fit(matrices[reference(z)],compiled,tag))
        parameters.extend(params)
        allrows.extend(currents);allinputs.extend(signals);results.append(checks)
    save('wiring_currents.csv',allrows)
    save('wiring_inputs.csv',allinputs)
    save('wiring_motor.csv',motors)
    if strengths:
        save('wiring_fitted_changes.csv',strengths)
    else:
        (P/'wiring_fitted_changes.csv').write_text('run,source,target,previous_uS,fitted_uS,previous_reversal_mV,fitted_reversal_mV\n')
    if parameters:save('wiring_fitted_settings.csv',parameters)
    (P/'wiring_checks.json').write_text(json.dumps(results,indent=2))
