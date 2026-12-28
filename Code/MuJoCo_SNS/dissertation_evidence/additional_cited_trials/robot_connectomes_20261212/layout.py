from paths_local import *
sys.path.insert(0,str(appdir))
import controller_library as lib, project
from collections import defaultdict
import copy
# Diagram coordinates in the Connectome Editor, with a common bilateral center line.
places={'Drive':(1100,75,'Tonic drive','#E4EAF5'),'Commissural':(1100,270,'Commissural INs','#E4EAF5'),'Posture':(1100,770,'Posture & balance','#E4EAF5'),
        'RG':(640,270,'RG','#FFE5A4'),'PF':(640,520,'PF','#BCE9DF'),'MN':(640,770,'MN','#BADCF3'),
        'Contact':(180,270,'foot input','#F3EAE1'),'Reflex INs':(180,520,'Ib INs','#F3EAE1'),'Afferents':(180,770,'Ia, II, Ib','#F3EAE1')}
def channel(n):
 layer=n['layer']
 if layer in ('Drive','Commissural','Posture'):return layer,'Shared'
 return layer,lib.side(n['label'])
def typ(n):
 s=n['label'];l=n['layer']
 if l in ('Drive','Posture'):return 'DRIVE'
 if l=='Commissural':return 'IN-C'
 if s.startswith('IBEXC'):return 'IN-Ib+'
 if s.startswith('LBIN'):return 'IN-LBIN'
 if l=='PF' and not s.startswith('PF_IN'):return 'HC-PF-'+s[3]
 return lib.kind(s,l)
def sublayout(group,layer):
 for i,n in enumerate(group):
  name=n['label']
  n['type']=typ(n)
  col=places[layer][3]
  if n['type'].startswith('IN-') and layer in ('RG','PF'):col='#F3D2C8'
  if layer=='RG':
   x=160 if 'E' in name else 640;y=85 if name.startswith('RG') else 325;w=225
  elif layer=='PF':
   x,y={'PF_E1':(170,90),'PF_E2':(170,430),'PF_F1':(1130,90),'PF_F2':(1130,430),'PF_IN_E':(470,260),'PF_IN_F':(830,260)}[name[:-2]]
   w=245
  else:
   cols=3 if len(group)<=9 else 5 if len(group)<40 else 9
   w=330 if layer in ('MN','Afferents','Reflex INs') else 305
   x=205+(i%cols)*(w+44);y=80+(i//cols)*115
  n.update(x=x,y=y,view={'width':w,'height':76,'fill':col})
def connect(e,a,b):
 l=a['scope']['layer'];k=b['scope']['layer']
 def pt(aa,bb,points=[]):
  def port(portface):
   return dict(side={'t':'top','b':'bottom','l':'left','r':'right'}[portface[0]],offset=float(portface[1:])/100)
  e.update(fromPort=port(aa),toPort=port(bb),pts=[dict(x=x,y=y) for x,y in points])
 if a['x'] in (180,640) or b['x'] in (180,640):side=-1
 else:side=1
 inward='r' if side<0 else 'l';outward='l' if side<0 else 'r'
 if l=='Drive':
  pt(outward+'50','t50',[(b['x'],a['y'])])
 elif l=='Posture' and k=='RG':
  x=1100+side*244
  pt(outward+'16',inward+'82',[(x,736),(x,302)])
 elif l=='RG' and k=='Commissural':pt(inward+'22',outward+'22')
 elif l=='Commissural':pt(outward+'52',inward+'52')
 elif (l,k) in [('RG','PF'),('PF','MN')]:pt('b50','t50')
 elif l=='Reflex INs' and k=='Contact':pt('t50','b50')
 elif l=='Afferents' and k=='Reflex INs':pt('t50','b50')
 elif (l,k)==('RG','Reflex INs'):
  x=1100+side*690
  pt(outward+'84',inward+'27',[(x,304),(x,497)])
 elif (l,k)==('Reflex INs','MN'):
  x=1100+side*690
  pt(inward+'73',outward+'16',[(x,543),(x,736)])
 else:
  o='44' if e['sign']=='exc' else '74'
  if l=='Contact':o='22' if e['sign']=='exc' else '52'
  if l=='Posture':pt(outward+o,inward+o)
  else:pt(inward+o,outward+o)
def inside(e,layer):
 if layer!='PF':return
 left=e['from'].startswith(('PF_E','PF_IN_E'))
 top=e['from'].endswith(('1_l','1_r')) or e['to'].endswith(('1_l','1_r'))
 if e['sign']=='exc':
  e['fromPort']=dict(side='right' if left else 'left',offset=.5)
  e['toPort']=dict(side='top' if top else 'bottom',offset=.5)
  e['pts']=[dict(x=470 if left else 830,y=90 if top else 430)]
 else:
  offset=.11 if left else .36
  e['fromPort']=dict(side='right' if left else 'left',offset=offset if top else 1-offset)
  e['toPort']=dict(side='bottom' if top else 'top',offset=.5)
  turn=(160 if left else 190) if top else (360 if left else 330)
  xx=634 if left else 666
  e['pts']=[dict(x=xx,y=260+(1 if top else -1)*76*(offset-.5)),dict(x=xx,y=turn),dict(x=1130 if left else 170,y=turn)]
def verify(d,key):
 ns,es,ps=project.flatten(d)
 src=read(here/(key+'.json'))
 assert {n['id']:(n['label'],n['model']) for n in ns}=={n['id']:(n['label'],n['model']) for n in src['nodes']}
 assert {e['id']:(e['source_id'].split('/')[-1],e['target_id'].split('/')[-1],e['synapse']) for e in es}=={e['id']:(e['fromId'],e['toId'],e['synapse']) for e in src['edges']}
 byid={n['runtime_id']:n['label'] for n in ns}
 assert [(p['index'],p['name'],byid[p['runtime_node']],p['gain']) for p in ps]==[(p['index'],p['name'],p['target'],p['gain']) for p in src['source_context']['input_ports']]
 return {'cells':len(ns),'nonzero_synapses':len(es),'port_bindings':len(ps)}
def diagram(key):
 d=read(here/(key+'.json'))
 if key=='robot2372':d['title']='54-route robotbody  |  Stage 5, reduced lift'
 groups=defaultdict(list);homes={};ids={}
 for n in d.pop('nodes'):groups[channel(n)].append(n)
 d['nodes']=[];d['inputs']=[];d['presentation']=dict(style='schematic',bilateral_overview_version=1,bundle_module_wires=True)
 for (layer,side),group in groups.items():
  x,y,title,col=places[layer]
  if side=='Right':x=2200-x
  if side!='Shared':title=side+' '+title
  if layer=='RG':title+='\n2 cells + 2 INs'
  elif layer=='PF':title+='\n4 cells + 2 INs'
  elif layer=='Contact':title+='\nHeel, toe, load'
  elif len(group)>1:title+='\n'+str(len(group))+' cells'
  mod=dict(id=layer.replace(' ','_')+'_'+side,type='SUB',label=title,scope=dict(layer=layer,side=side),x=x,y=y,view=dict(width=285,height=100,fill=col),sub=dict(nodes=group,edges=[],presentation=dict(style='schematic')))
  d['nodes'].append(mod)
  sublayout(group,layer)
  for n in group:homes[n['id']]=mod;ids[n['label']]=n['id']
 old=d['edges'];d['edges']=[]
 for e in old:
  a,b=homes[e['fromId']],homes[e['toId']]
  if a is b:inside(e,a['scope']['layer']);a['sub']['edges'].append(e);continue
  for k,m in [('from',a),('to',b)]:
   e[k+'Path']=[e[k+'Id']];e[k+'Id']=m['id']
  connect(e,a,b);d['edges'].append(e)
 for p in d['source_context']['input_ports']:
  id=ids[p['target']]
  d['inputs'].append(dict(**p,id='port_'+str(p['index']),node_id=homes[id]['id'],node_path=[id]))
 d=project.normalize(d)
 print(key,verify(d,key))
 save(out/(key+'.sns.json'),d)
 (out/('Open_'+key+'.cmd')).write_text('@echo off\nsetlocal\nset "CONDA_PREFIX=D:\\Anaconda\\envs\\myo"\nset "PYTHONPATH=D:\\Users\\Ben Bolen\\ConnectomeEditorRuntime\\isolated_6_8_3"\nstart "" "D:\\Anaconda\\envs\\myo\\pythonw.exe" "'+str(appdir/'app.py')+'" "%~dp0'+key+'.sns.json"\n',encoding='ascii')
if __name__=='__main__':
 for k in ('robot2372','AARL_Y7'):diagram(k)
 checkpoint('Prepared the two bilateral Connectome Editor projects. Compared every nested neuron, nonzero synapse, and input binding with the source matrices.')

