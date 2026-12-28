"""Lossless editable connectome documents and atomic file sessions."""
from __future__ import annotations
import copy,hashlib,json,math,os,tempfile,uuid
from pathlib import Path

SCHEMA='sns-connectome-project/1'
PHYSICAL={'MUSCLE','ADAPTER','SPINDLE','TENDON','PORT-load'}
class ProjectError(ValueError):pass
def clone(x):return copy.deepcopy(x)
def fresh(prefix):return prefix+'_'+uuid.uuid4().hex
def fingerprint(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def node_model(kind='graded'):
    return {'kind':kind,'capacitance_nF':30.0,'conductance_uS':1.0,'rest_mV':0.0,'bias_nA':0.0}

# GENTLE108 NEURON_NAMES.csv. The archived execution records do not carry
# physical adapters, so only this exact ledger inherits the native convention.
W2L108_NEURON_SHA256 = '20b8a1cd698327dbb6527613eb1c37212f0f6b96291c5ce7cb45cc8c2fb4c6a1'

def classify_w2l_ia(nodes, *, adapters=(), neuron_sha256=None):
    """Use the spindle input to distinguish the two W2L cells called Ia."""
    physical = {a['target_id'] for a in adapters or () if isinstance(a, dict)
                and a.get('direction') == 'PhysicalToNode' and a.get('source_data_type') == 'Ia'
                and a.get('target_id')}
    ledger = neuron_sha256 == W2L108_NEURON_SHA256
    if not physical and not ledger:
        return
    def cells(items):
        for n in items:
            if n.get('sub') is not None:
                yield from cells(n['sub']['nodes'])
            else:
                yield n
    by_name = {}
    for n in cells(nodes):
        record = n.get('source_record') or {}
        if not isinstance(record, dict):
            continue
        name = record.get('NativeName') or record.get('native_name')
        if name and n['id'] == (record.get('ID') or record.get('native_id')):
            by_name[name] = n
    for side in ('L', 'R'):
        for joint in ('Hip', 'Knee', 'Ank'):
            for action in ('ext', 'flx'):
                name = f'{side} {joint} {action} Ia'
                aff, inhibitory = by_name.get(name+' IN'), by_name.get(name)
                if aff is None or inhibitory is None:
                    continue
                # Here "IN" marks the physical input. The other cell receives
                # both that input and PF excitation and inhibits the antagonist.
                if ledger or (aff['id'] in physical and inhibitory['id'] not in physical):
                    aff.update(type='SN-Ia', layer='Afferents')
                    inhibitory.update(type='IN-IaIN', layer='Reflex INs')
def normalize(document):
    """Preserve arbitrary fields; normalize only editable graph identities."""
    doc=clone(document)
    if not isinstance(doc,dict) or not isinstance(doc.get('nodes'),list):
        raise ProjectError('Open an editor project with nodes and edges. Compiled-source ledgers require a source-specific adapter.')
    if 'chemical_edges' in doc and 'edges' not in doc:
        raise ProjectError('This is a compiled-source ledger, not an editor project. Use a source-specific import adapter.')
    def graph(g):
        g.setdefault('edges',g.get('synapses',[]))
        for n in g['nodes']:
            n.setdefault('id',fresh('n'));n.setdefault('label',n.get('name',n['id']));n.setdefault('x',0);n.setdefault('y',0)
            if 'type' not in n:raise ProjectError('A node lacks an editor block type. Source ledgers need an explicit adapter.')
            if n.get('sub') is not None:graph(n['sub'])
            elif n['type'] not in PHYSICAL:n.setdefault('model',{'kind':'unresolved'})
        byid={n['id']:n for n in g['nodes']};bylabel={}
        for n in g['nodes']:bylabel.setdefault(n['label'],[]).append(n)
        for e in g['edges']:
            e.setdefault('id',fresh('e'))
            for side in ('from','to'):
                key=side+'Id'
                if key not in e:
                    if e.get(side) in byid:e[key]=e[side]
                    elif len(bylabel.get(e.get(side),[]))==1:e[key]=bylabel[e[side]][0]['id']
                    else:raise ProjectError(f'Unresolved or ambiguous endpoint: {e.get(side)}')
                if e[key] not in byid:raise ProjectError('Missing endpoint '+str(e[key]))
                e[side]=byid[e[key]]['label']
            e.setdefault('pts',[])
            if e.get('kind')!='physical' and 'synapse' not in e:
                e['synapse']={'gmax_uS':e.get('gain',0.5),'reversal_mV':None,'threshold_mV':None,'saturation_mV':None}
    graph(doc);doc.setdefault('schema',SCHEMA);doc.setdefault('clock',{'dt_ms':2.0})
    validate(doc)
    return doc
def validate(doc):
    def finite(x):
        if isinstance(x,float) and not math.isfinite(x):raise ProjectError('Non-finite parameter')
        if isinstance(x,dict):
            for v in x.values():finite(v)
        elif isinstance(x,list):
            for v in x:finite(v)
    finite(doc)
    def graph(g):
        ids=[n['id'] for n in g['nodes']]
        if len(ids)!=len(set(ids)):raise ProjectError('Duplicate node IDs in a subsystem')
        edges=g.get('edges',[]);eids=[e['id'] for e in edges]
        if len(eids)!=len(set(eids)):raise ProjectError('Duplicate edge IDs')
        by={n['id']:n for n in g['nodes']}
        def endpoint(e,side):
            key=e[side+'Id']
            if key not in by:raise ProjectError('Dangling edge '+e['id'])
            n=by[key]
            for child in e.get(side+'Path',[]):
                if not n.get('sub'):raise ProjectError('Boundary path enters a non-subsystem')
                n=next((x for x in n['sub']['nodes'] if x['id']==child),None)
                if n is None:raise ProjectError('Missing child boundary endpoint '+str(child))
        for e in edges:
            endpoint(e,'from');endpoint(e,'to')
        for n in g['nodes']:
            if n.get('sub') is not None:graph(n['sub'])
    graph(doc);return True
def flatten(doc):
    """Return actual neurons and edges behind nested display modules."""
    doc=normalize(doc);ns=[];es=[];ports=[]
    def graph(g,prefix=()):
        by={n['id']:n for n in g['nodes']}
        def resolve(e,side):
            path=[e[side+'Id'],*e.get(side+'Path',[])];n=by[path[0]]
            for child in path[1:]:n=next(x for x in n['sub']['nodes'] if x['id']==child)
            if n.get('sub') is not None:raise ProjectError('Bind the boundary wire to a child neuron before Build: '+e['id'])
            return '/'.join((*prefix,*path))
        for n in g['nodes']:
            if n.get('sub') is not None:graph(n['sub'],(*prefix,n['id']))
            else:ns.append({**clone(n),'runtime_id':'/'.join((*prefix,n['id']))})
        for e in g.get('edges',[]):es.append({**clone(e),'source_id':resolve(e,'from'),'target_id':resolve(e,'to')})
        for p in g.get('inputs',[]):ports.append({**clone(p),'runtime_node':'/'.join((*prefix,p['node_id'],*p.get('node_path',[])))})
    graph(doc);return ns,es,ports

class FileSession:
    def __init__(self):self.paths={};self.hashes={};self.native_hashes={}
    def open(self,path,tab):
        path=Path(path).resolve()
        if path.suffix.lower() in ('.asim','.aproj'):
            from native_w2l import read_model
            doc=read_model(path);self.native_hashes[tab]=dict(doc['native']['source_files'])
            sidecar=path.with_suffix('.editor.json')
            if sidecar.exists():self.native_hashes[tab][str(sidecar)]=fingerprint(sidecar)
        else:
            doc=normalize(json.loads(path.read_text(encoding='utf-8-sig')))
            native, source = doc.get('native'), doc.get('source')
            classify_w2l_ia(doc['nodes'],
                            adapters=native.get('adapters') if isinstance(native,dict) else (),
                            neuron_sha256=source.get('neuron_sha256') if isinstance(source,dict) else None)
        def classify(graph):
            for node in graph['nodes']:
                if node.get('sub') is not None:classify(node['sub'])
                elif node.get('source_record') and node['type']=='IN-IaIN':
                    for prefix,kind in [('IIIN_','IN-IIIN'),('IIX_','IN-IIX'),('IBIN_','IN-IbIN'),('IbIN_','IN-IbIN')]:
                        if node['label'].startswith(prefix):node['type']=kind
        classify(doc)
        from graph_ops import bilateral_overview
        doc=bilateral_overview(doc)
        self.paths[tab]=path;self.hashes[tab]=fingerprint(path)
        return doc
    def save(self,doc,tab,path=None):
        doc=normalize(doc);destination=Path(path).resolve() if path else self.paths.get(tab)
        if destination is None:raise ProjectError('Use Save As to choose a project file.')
        if destination.suffix.lower() in ('.asim','.aproj'):
            if destination==self.paths.get(tab):
                for name,expected in self.native_hashes.get(tab,{}).items():
                    if not Path(name).exists() or fingerprint(name)!=expected:raise ProjectError('A native model or its companion changed outside the editor. Reopen it or use Save As.')
            from native_files import save_model
            doc,hashes=save_model(doc,destination,self.paths.get(tab));self.native_hashes[tab]=hashes
            self.paths[tab]=destination;self.hashes[tab]=fingerprint(destination)
            return destination,doc
        if destination==self.paths.get(tab) and destination.exists() and fingerprint(destination)!=self.hashes.get(tab):
            raise ProjectError('This file changed outside the editor. Reopen it or use Save As to preserve both versions.')
        destination.parent.mkdir(parents=True,exist_ok=True)
        data=json.dumps(doc,ensure_ascii=False,indent=2,allow_nan=False).encode('utf-8')
        fd,temp=tempfile.mkstemp(prefix='.'+destination.name+'.',suffix='.tmp',dir=destination.parent)
        try:
            with os.fdopen(fd,'wb') as stream:stream.write(data);stream.flush();os.fsync(stream.fileno())
            os.replace(temp,destination)
        finally:
            if os.path.exists(temp):os.unlink(temp)
        self.paths[tab]=destination;self.hashes[tab]=fingerprint(destination)
        return destination,doc
