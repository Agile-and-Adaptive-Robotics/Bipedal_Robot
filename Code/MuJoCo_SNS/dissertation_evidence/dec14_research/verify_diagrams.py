"""Read-only audit of the 15 printed Connectome Editor diagrams.

Run python -B verify_diagrams.py [--json] from any directory. No imports from
the drawing code, no network simulation, and no writes. Exit status is nonzero
if a drawing, signed synapse, port, editor type, or geometric assertion fails.
Geometry covers centerlines and node bounds. Stroke clearance, caption layout,
and readability at publication size require separate visual inspection.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations
from xml.etree import ElementTree as ET
import argparse, csv, json, math, os, re, sys

W = Path(__file__).resolve().parent
C = W/'Connectomes'
SNS = Path(os.environ.get('SNS_SOURCE', 'D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS'))
families = {'AARL-biped-model':'aarl', 'BiW2Lvar+':'biw2lvarplus_pelvic',
            'W2L':'w2l', 'W2Lvar':'w2lvar', 'robot2372':'robot2372',
            's3k':'s3k', 'syn6':'syn6'}
expected = {f'{name}_{panel}':W/'netdata'/(base+'.csv')
            for name,base in families.items() for panel in 'AB'}
expected['Knee_reflexes'] = W/'knee/synapses.csv'
EPS = 1e-5

def known_types():
    base = (SNS/'spinal/connectome_block_editor.html').read_text('utf8').split('const TYPES = {')[1].split('};')[0]
    desktop = (SNS/'connectome_app/build_frontend.py').read_text('utf8')
    return set(re.findall(r'"?([A-Za-z][\w+-]*)"?\s*:\s*\{\s*shape\s*:',base+'\n'+desktop))

def read(p):
    return json.loads(p.read_text('utf-8-sig'))

def coords(point):
    return float(point['x']), float(point['y'])

def diff(p,q):
    return p[0]-q[0], p[1]-q[1]

def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]

def port(node,spec):
    u,v = {'left':(-1,0),'right':(1,0),'top':(0,-1),'bottom':(0,1)}[spec['side']]
    f = float(spec['offset'])
    if not 0 <= f <= 1:
        raise ValueError('port offset outside [0,1]')
    x,y = coords(node)
    return (x+node['view']['width']*(u/2 if u else f-.5),
            y+node['view']['height']*(v/2 if v else f-.5)),(u,v)

def inside(a,b,node):
    # Clip the segment to the open interior of the rectangular editor bounds.
    lo,hi = 0.,1.
    for t,z,c,w in zip(a,b,coords(node),[node['view']['width'],node['view']['height']]):
        r = w/2-EPS
        if abs(z-t)<EPS:
            if abs(t-c)>=r: return False
        else:
            start,end=sorted(((c-r-t)/(z-t),(c+r-t)/(z-t)))
            lo,hi=max(lo,start),min(hi,end)
            if hi<=lo: return False
    return True

def coincident(a,b,c,d):
    u = diff(b,a)
    L = math.hypot(*u)
    if L < EPS: return 0.
    u = u[0]/L,u[1]/L
    perp = -u[1],u[0]
    if max(abs(dot(diff(z,a),perp)) for z in (c,d))>EPS: return 0.
    lo,hi = sorted(dot(diff(z,a),u) for z in (c,d))
    return max(0.,min(L,hi)-max(0.,lo))

def printed(path):
    # Absolute SVG commands from the editor. Each bridge is a semicircle.
    tokens = iter(path.split())
    def point():return float(next(tokens)),float(next(tokens))
    if next(tokens)!='M':raise ValueError('Missing M in SVG')
    pt=point()
    yield pt
    for op in tokens:
        start=pt
        if op=='L':pt=point()
        elif op=='Q':
            ctrl,pt=point(),point()
            for j in range(1,17):
                t=j/17
                yield tuple((1-t)**2*a+2*t*(1-t)*b+t*t*c for a,b,c in zip(start,ctrl,pt))
        elif op=='A':
            r1,r2=point()
            rotation,large,sweep=(int(next(tokens)) for _ in range(3))
            pt=point()
            if r1!=r2 or large or rotation or abs(math.dist(pt,start)-2*r1)>EPS:
                raise ValueError('Unexpected arc in '+path)
            x,y=(a+b for a,b in zip(pt,start))
            u,v=diff(start,pt)
            for j in range(1,18):
                theta=math.pi*j/18*(1 if sweep else -1)
                yield ((x+u*math.cos(theta)-v*math.sin(theta))/2,
                       (y+u*math.sin(theta)+v*math.cos(theta))/2)
        else:raise ValueError('Unknown SVG command '+op)
        yield pt

def entry(r):
    if 'src' in r:   # Knee demo potentials are absolute, resting below 0 mV.
        a,b,g,V,L = r['src'],r['dst'],float(r['g_uS']),float(r['Esyn_mV']),float(r['ThrPre_mV'])
        return (a,b),('exc' if V==0 else 'inh',g,V,L,L+float(r['SlopePre_mV']))
    if 'destination' in r:
        return (r['source'],r['destination']),(r['sign'],float(r['conductance_uS']),float(r['reversal_mV']),
                                              float(r['threshold_mV']),float(r['saturation_mV']))
    return (r['source'],r['target']),({'-':'inh','+':'exc'}[r['sign']],float(r['max_uS']),
            float(r['reversal_mV']),float(r['onset_mV']) if r['onset_mV'] else None,
            float(r['saturation_mV']) if r['saturation_mV'] else None)

def verify(p,ref,types):
    errors,warnings=[],[]
    name=p.name.removesuffix('.sns.json')
    with ref.open(encoding='utf-8-sig',newline='') as fp:
        rows=list(csv.DictReader(fp))
    db={entry(r)[0]:(entry(r)[1],r) for r in rows}
    if len(rows)!=len(db):errors.append('Duplicate source and destination in reference CSV')
    doc=read(p)
    geom=read(p.parent/(name+'.paths.json'))
    svg=ET.parse(p.parent/(name+'.svg')).getroot()
    ns={n['id']:n for n in doc['nodes']}
    es=doc['edges']
    if len(ns)!=len(doc['nodes']) or len({e['id'] for e in es})!=len(es):errors.append('Duplicate editor ID')
    if len(geom['N'])!=len(ns) or len(geom['E'])!=len(es):errors.append('Stale paths.json census')
    if doc['schema']!='sns-connectome-project/1':errors.append('Unexpected schema')
    for n in ns.values():
        typ=n['type']; sr=n['source_id']
        if typ not in types:errors.append(f'{sr} unknown native type {typ}')
        if not n['label'].strip() or not sr:errors.append(f'{n["id"]} missing label or source ID')
        if n['role'] in ('MN','MUSCLE') and typ!=n['role']:errors.append(f'{sr} inconsistent {typ} and {n["role"]}')
        if n['role']=='IN' and not typ.startswith('IN-'):errors.append(f'{sr} invalid interneuron type {typ}')
        if n['role']=='RG':
            phase='E' if '_E_' in sr or sr.endswith(' ext') else 'F'
            if typ!='HC-RG-'+phase:errors.append(f'{sr} phase disagrees with {typ}')
        if n['role']=='sense':
            expect=next(('SN-'+tag for tag in ['Ia','II','Ib','heel','toe'] if tag.lower() in n['label'].lower().split()),None)
            if expect and expect!=typ:errors.append(f'{sr} label and type disagree, expected {expect}, saw {typ}')
        if n['role']=='PF':
            if sr.startswith(('PF_BI_JOINT','PF_S')) and typ!='PF':
                warnings.append(f'{sr} is a PF channel. Consider the neutral desktop PF type.')
            elif sr.startswith(('PF_E','PF_F')) and typ!='HC-PF-'+sr[3]:
                errors.append(f'{sr} phase disagrees with {typ}')
        if sr.startswith('VEST_') and typ=='PORT-load':
            warnings.append('The vestibular input is typed PORT-load. The source robot editor project uses DRIVE.')
        if n['role']=='RC' and typ!='RC':errors.append(f'{sr} missing RC type')
    for a,b in combinations(ns.values(),2):
        if all(abs(a[k]-b[k])<(a['view'][v]+b['view'][v])/2-EPS for k,v in [('x','width'),('y','height')]):
            errors.append(f'Overlapping blocks {a["id"]} and {b["id"]}')
    texts=Counter(e.text or '' for e in svg if e.tag.endswith('}text'))
    labels=Counter(line for n in ns.values() for line in n['label'].split('\n'))
    if labels-texts:errors.append('Missing printed labels '+str(labels-texts))
    strokes=[(e,svg[i+1]) for i,e in enumerate(svg) if e.tag.endswith('}path') and e.get('stroke')!='white']
    if len(strokes)!=len(es):errors.append(f'{len(strokes)} printed lines for {len(es)} paths')
    width,height=float(svg.get('width')),float(svg.get('height'))
    if height!=doc['presentation']['paper']['height']:errors.append('SVG page height disagrees with the project')
    segments=[]; seen=set()
    for e,g,(stroke,marker) in zip(es,geom['E'],strokes):
        pre,post=ns[e['fromId']],ns[e['toId']]
        link=pre['source_id'],post['source_id']
        label=e['id']+' '+link[0]+' -> '+link[1]
        if pre['label']!=e['from'] or post['label']!=e['to']:errors.append(label+' endpoint label mismatch')
        if e['sign']=='physical':
            if e.get('kind')!='physical' or not e.get('map',{}).get('quantity') or 'synapse' in e:
                errors.append(label+' physical link encoding')
            if (pre['role'],post['role']) not in [('MN','MUSCLE'),('MUSCLE','sense')]:
                errors.append(label+' invalid physical signal direction')
        else:
            if link not in db:errors.append(label+' absent in reference CSV')
            else:
                (sign,gmax,rev,on,off),record=db[link]
                s=e['synapse']
                if link in seen:errors.append(label+' duplicate chemical projection')
                seen.add(link)
                if record!=e['source_record']:errors.append(label+' source record changed')
                if sign!=e['sign'] or (sign=='inh')!=(rev<0):errors.append(label+' wrong polarity')
                if not gmax>0 or e['gain']!=gmax:errors.append(label+' gain mismatch')
                for field,value in [('gmax_uS',gmax),('reversal_mV',rev),('threshold_mV',on),('saturation_mV',off)]:
                    if s.get(field)!=value:errors.append(f'{label} {field} expected {value} found {s.get(field)}')
        pts=[coords(q) for q in g['points']]
        if g['points'][1:-1]!=e['pts']:errors.append(label+' stale editor waypoints')
        if not all(0<=x<=width and 0<=y<=height for x,y in pts):errors.append(label+' outside SVG')
        for side,k,j,node in [('fromPort',0,1,pre),('toPort',-1,-2,post)]:
            loc,normal=port(node,e[side])
            if math.dist(pts[k],loc)>EPS or dot(normal,diff(pts[j],pts[k]))<=EPS:
                errors.append(label+' bad '+side)
        if stroke.get('d')!=g['svg'][1]['attrs']['d']:errors.append(label+' stale printed route')
        line=list(printed(stroke.get('d')))
        if math.dist(line[0],pts[0])>EPS or math.dist(line[-1],pts[-1])>EPS:errors.append(label+' SVG endpoint mismatch')
        if e['sign']=='inh':
            valid=marker.tag.endswith('}circle') and marker.get('fill')!='white'
            if valid:
                center=float(marker.get('cx')),float(marker.get('cy'))
                valid=abs(math.dist(center,pts[-1])-float(marker.get('r')))<EPS
        else:
            valid=marker.tag.endswith('}polygon') and ((marker.get('fill')=='white')==(e['sign']=='exc'))
            if valid and e['sign']=='exc':
                _,normal=port(post,e['toPort'])
                for symbol in [marker.get('points'),g['svg'][2]['attrs']['points']]:
                    tip,p1,p2=[tuple(map(float,v.split(','))) for v in symbol.split()]
                    mid=tuple((a+b)/2 for a,b in zip(p1,p2))
                    valid=(valid and math.dist(mid,pts[-1])<EPS
                           and abs(dot(diff(p1,p2),normal))<EPS
                           and dot(diff(tip,mid),normal)>10
                           and abs(dot(diff(tip,mid),diff(p1,p2)))<EPS)
            elif valid:
                tip=tuple(map(float,marker.get('points').split()[0].split(',')))
                valid=math.dist(tip,pts[-1])<2
        if not valid:errors.append(label+' printed polarity marker')
        for nd in ns.values():
            if any(inside(a,b,nd) for a,b in zip(line,line[1:])):
                errors.append(label+' enters block '+nd['id'])
        for a,b in zip(pts,pts[1:]):
            if math.dist(a,b)<EPS:errors.append(label+' zero-length segment')
            for x,y,other in segments:
                L=coincident(a,b,x,y)
                if L>EPS:errors.append(f'{label} shares {L:.2f} px with {other}')
            segments.append((a,b,label))
    if name=='Knee_reflexes' and seen!=set(db):errors.append('Knee projection census differs from reference')
    if name.endswith('_B'):
        targets={n['source_id'] for n in ns.values() if n['type']=='IN-IaIN'}
        required={(a,b) for (a,b) in db if b in targets and (a.startswith('PF_') or ' PF ' in a)}
        if required-seen:errors.append('Missing PF input to Ia IN '+str(sorted(required-seen)))
    return dict(nodes=len(ns),labels=dict(labels),types=dict(Counter(n['type'] for n in ns.values())),
                signs=dict(Counter(e['sign'] for e in es)),errors=errors,warnings=warnings)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--json',action='store_true')
    args=ap.parse_args()
    types=known_types()
    result={}
    for name,ref in expected.items():
        matches=list(C.glob('*/'+name+'.sns.json'))
        try:
            if len(matches)!=1:raise ValueError(f'{len(matches)} matching files')
            result[name]=verify(matches[0],ref,types)
        except Exception as ex:
            result[name]={'errors':[f'{type(ex).__name__} {ex}'],'warnings':[]}
    if args.json:print(json.dumps(result,indent=2))
    else:
        for name,r in result.items():
            print(name,'FAIL' if r['errors'] else 'PASS',r.get('nodes','?'),r.get('signs',{}))
            for line in r['errors']:print('  ERROR',line)
            for line in r['warnings']:print('  note',line)
        print('Total',len(result),'projects,',sum(len(r['errors']) for r in result.values()),'errors')
    return int(any(r['errors'] for r in result.values()))

if __name__=='__main__':sys.exit(main())
