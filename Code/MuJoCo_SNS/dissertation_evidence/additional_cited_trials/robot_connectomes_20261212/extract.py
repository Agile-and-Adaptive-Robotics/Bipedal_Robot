from paths_local import *
import numpy as np,mujoco
from collections import Counter
assert mujoco.__version__=='2.3.7'
key=sys.argv[1]
os.environ.pop('AARL_NET',None)
if key=='AARL_Y7':
 sys.path[:0]=[str(frozen),str(sp),str(sp/'w2l_cpg'),str(sp.parent/'robot_torso')]
 import build_network as bn,params
 executed=read(origin)
 for mod in (bn,params):assert digest(Path(mod.__file__))==executed[Path(mod.__file__).name]['sha256']
 model=mujoco.MjModel.from_xml_path(str(xml))
 names=[model.actuator(i).name for i in range(model.nu)]
 assert names==meta['actuator_names']
 params.G.update(c1_gain=.15,v3_gain=0.,heel_rge=.15,toe_rge=.05)
 p=meta['run_options']
 params.TAU['rg_nap_h']=p['rg_tau_h']
 net=bn.build(names,dt=.002,interleg=True)
 assert len(net.idx)==meta['neuron_count']
 c=net.compiled
 paths=[xml,origin,y7/'joint/native_bpa.json',y7/'cad_physical_allocator.py']
 title='AARL biped  |  AH001, Y7'
 note='RG timing drives the movement targets. An external torque allocator supplies motor currents that compensate incoming MN synaptic current.'
else:
 assert key=='robot2372'
 sys.path[:0]=[str(sp.parent),str(sp)]
 import robotbody_curriculum as r
 bn=r.BN;params=r.P
 cfg=sp.parent/'robotbody_curriculum_reference/selected_reduced_lift.json'
 p=read(cfg)['parameters']
 model,names,_,_=r.model_and_routes(.002,'ground')
 net=r.NeuralControl(names,5,p).n
 c=net.compiled.c
 assert len(net.idx)==264
 assert np.array_equal(c.g_max_non[net.compiled.post,net.compiled.pre],net.compiled.gmax)
 title='Robot2372  |  Stage 5, reduced lift'
 paths=[cfg,Path(r.__file__)]
 note='Motor-neuron voltages set the pressure commands, with a standing bias current for each route.'
paths+=[Path(bn.__file__),Path(params.__file__)]
assert len(names)==54
pop=net.net.populations
print(list(net.idx)[:51],len(net.inputs),len(pop),len(net.net.connections),c.input_connectivity.shape)
print(list(pop[0]['type'].params.keys()),list(pop[net.idx['RG_E_r']]['type'].params.keys()))
labels=[z['name'] for z in pop]
assert all(net.idx[name]==i for i,name in enumerate(labels))
def layer(n):
 if n.startswith(('InF_','InE_','RG_')):return 'RG'
 if n.startswith('PF_'):return 'PF'
 if n.startswith('MN_'):return 'MN'
 if n.startswith(('Ia_','II_','Ib_')):return 'Afferents'
 if n.startswith(('TOE_','HEEL_','LBIN_')):return 'Contact'
 if n.startswith('IBEXC'):return 'Reflex INs'
 if n.startswith('CIN_'):return 'Commissural'
 if n.startswith(('POSTURE','VEST_','BAL_')):return 'Posture'
 if n=='DRIVE':return 'Drive'
 raise ValueError(n)
nodes=[]
for i,n in enumerate(labels):
 par=pop[i]['type'].params
 nodes.append(dict(id='n'+str(i),label=n,layer=layer(n),model=dict(kind='persistent_NaP' if par.get('gated') else 'graded',capacitance_nF=c.c_m[i]*1000,conductance_uS=c.g_m[i],rest_mV=c.V_rest[i],bias_nA=c.i_b[i]),source_record=dict(neuron_index=i,source_neuron_parameters=par),x=0,y=0))
edges=[]
for i,(b,a) in enumerate(zip(*np.nonzero(c.g_max_non))):
 g=c.g_max_non[b,a];v=c.del_e[b,a]
 edges.append({'id':'e'+str(i),'fromId':nodes[a]['id'],'toId':nodes[b]['id'],'from':labels[a],'to':labels[b],'sign':'exc' if v>c.V_rest[b] else 'inh','gain':g,'synapse':{'gmax_uS':g,'reversal_mV':v,'threshold_mV':c.e_lo[b,a],'saturation_mV':c.e_hi[b,a]},'pts':[]})
assert len(net.inputs)==c.input_connectivity.shape[1]
ports=[dict(name=net.inputs[k],index=k,target=labels[i],gain=c.input_connectivity[i,k]) for i,k in zip(*np.nonzero(c.input_connectivity))]
print(Counter(n['layer'] for n in nodes),Counter((layer(e['from']),layer(e['to']),e['sign'])for e in edges))
print('sample',nodes[net.idx['RG_E_r']]['model'],len(edges))
save(here/(key+'.json'),dict(title=title,nodes=nodes,edges=edges,clock={'dt_ms':2},source={str(pth):digest(pth) for pth in paths},source_context=dict(routes=names,input_ports=ports,parameters=p,declared_connections=len(net.net.connections),note=note),editor_notice=note+' Diagram of nonzero compiled synapses. Native dynamics and external inputs require the original runner.'))
checkpoint('Extracted '+title+' from its controller constructor. '+str(len(nodes))+' neurons, '+str(len(edges))+' nonzero directed synapses, and '+str(len(net.inputs))+' input ports. No time stepping.')

