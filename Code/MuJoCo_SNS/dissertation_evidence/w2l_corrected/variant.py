"""New bilateral projection set for Ben's diagram. All labels are legacy names except as noted."""
import csv,json
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
DEFAULT={'c_ext':.08,'plantar_ib_in':.08,'heel_ib_in':1.,'heel_ib_rg':.08,'heel_ib_pf':.08,'heel_ib_mn':.08,'heel_cross':.08,'toe_plantar':1.}
for layer,val in [('rg',.02),('pf',.08)]:
    for syn in ('hip_flx_ia','hip_flx_ii','hip_ext_ii','ank_ext_ib'):
        DEFAULT[f'{syn}_{layer}_in']=val

def variant(net,BW,params):
    custom=dict(DEFAULT);custom.update(params)
    old=sorted(net.idx,key=net.idx.get)
    change={s+' V3':s+' ext CIN' for s in 'LR'}
    for s in 'LR':
        change[s+' c1']=s+' flx CIN'
    labs=[change.get(k,k) for k in old]
    net.idx={lab:i for i,lab in enumerate(labs)}
    for lab,pop in zip(labs,net.net.populations):pop['name']=lab
    for s in 'LR':
        for name in ('Hip ext II','heel Ib IN'):
            lab=f'{s} {name}'
            net.net.add_neuron(BW._neu(.02),name=lab)
            net.idx[lab]=len(net.idx)
    keep=[]; delrows=[]
    for c in net.net.connections:
        src=old[c['source']];dst=old[c['destination']]
        erase=(src.endswith(('heel contact','toe contact',' V3')) or 
             (src.endswith((' Ia',' II',' Ib')) and (' RG ' in dst or ' PF ' in dst)))
        if erase:
            delrows.append((src,dst))
        else:keep.append(c)
    assert len(delrows)==42,len(delrows)
    net.net.connections=keep
    labels={}
    def connect(a,b,key,exc):
        assert custom[key]>0
        net.net.add_connection(BW._syn(custom[key],exc=exc),a,b)
        labels[(a,b)]=key
    for s,o in (('L','R'),('R','L')):
        for layer in ('RG','Hip PF','Knee PF'):
            key='rg' if layer=='RG' else 'pf'
            for pre,action,channel,sign in [('Hip flx Ia IN','ext','hip_flx_ia',False),('Hip flx II','ext','hip_flx_ii',False),('Hip ext II','flx','hip_ext_ii',False),('Ank ext Ib','ext','ank_ext_ib',True)]:
                connect(f'{s} {pre}',f'{s} {layer} {action} IN',f'{channel}_{key}_in',sign)
        connect(f'{s} ext CIN',f'{o} RG ext IN','c_ext',True)
        a=f'{s} heel Ib IN'
        connect(f'{s} heel contact',a,'heel_ib_in',True)
        connect(f'{s} Ank ext Ib',a,'plantar_ib_in',True)
        connect(a,f'{s} RG ext','heel_ib_rg',True)
        connect(a,f'{o} RG flx','heel_cross',False)
        for pf in ('Hip','Knee'):
            connect(a,f'{s} {pf} PF ext','heel_ib_pf',True)
        for joint in ('Hip','Knee','Ank'):
            connect(a,f'{s} {joint} MN ext','heel_ib_mn',True)
        connect(f'{s} toe contact',f'{s} Ank MN ext','toe_plantar',True)
    net.n_synapses=len(net.net.connections)
    net.compile(.002)
    c=net.compiled
    assert len(net.idx)==100 and net.n_synapses==np.count_nonzero(c.g_max_non)==208
    net.variant_labels=labels
    net.disconnected=delrows
    return net
def export(net,prefix=''):
    c=net.compiled
    labs=sorted(net.idx,key=net.idx.get)
    rows=[]
    for i,j in zip(*np.nonzero(c.g_max_non)):
        pre=labs[j];post=labs[i]
        key=net.variant_labels.get((pre,post),'inherited')
        rows.append(dict(source=pre,destination=post,conductance_uS=c.g_max_non[i,j],reversal_mV=c.del_e[i,j],threshold_mV=c.e_lo[i,j],saturation_mV=c.e_hi[i,j],sign='exc' if c.del_e[i,j]>0 else 'inh',setting=key))
    cells=[]
    for i,n in enumerate(labs):
        label=n
        if n.endswith(' Ia IN'):label=n[:-3]+' receptor'
        elif n.endswith(' Ia'):label=n+' interneuron'
        elif n.endswith(' II'):label=n+' receptor'
        elif n.endswith(' Ib'):label=n+' force feedback'
        cells.append(dict(index=i,name=n,display=label,capacitance_uF=c.c_m[i],leak_uS=c.g_m[i],persistent_Na=bool(np.any(c.g_ion[:,i]))))
    for name,records in [('synapses',rows),('cells',cells)]:
        with (D/f'{prefix}{name}.csv').open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    (D/f'{prefix}connectome.json').write_text(json.dumps(dict(cells=cells,synapses=rows,removed=net.disconnected),indent=2))


