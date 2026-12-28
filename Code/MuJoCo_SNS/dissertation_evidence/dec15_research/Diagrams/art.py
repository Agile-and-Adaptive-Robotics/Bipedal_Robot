"""Offline publication export for the Connectome Editor. Use native project and SVG routines."""
from pathlib import Path
import csv,os,sys,json,subprocess,math,re,html,itertools,shutil
from collections import Counter
W=Path(__file__).resolve().parent; OUT=W/'Connectomes'; OUT.mkdir(exist_ok=True)
app=Path(os.getenv('SNS_SOURCE','D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS'))/'connectome_app'
sys.path[:0]=[str(app)];import project
sys.path.append('D:/Anaconda/Lib/site-packages')
import pymupdf as fitz
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def write(p,v):p.write_text(json.dumps(v,indent=1,ensure_ascii=False),encoding='utf8')
def chem(r):
    def x(*keys):
        for k in keys:
            if r.get(k) not in [None,'']:return float(r[k])
    low=x('threshold_mV','onset_mV','ThrPre_mV'); high=x('saturation_mV')
    if 'SlopePre_mV' in r:high=low+float(r['SlopePre_mV'])
    return dict(gmax_uS=x('max_uS','conductance_uS','g_uS'),reversal_mV=x('reversal_mV','E_mV','Esyn_mV'),threshold_mV=low,saturation_mV=high)
def pair(r):
    return (r.get('source',r.get('src')),r.get('target',r.get('destination',r.get('dst'))))
PALETTE={'RG':'#f9cb72','PF':'#ffe7a4','IN':'#b9dcf1','MN':'#9cd6ec','sense':'#c3e7d5','RC':'#d2d1ee','port':'#f1f3f5','MUSCLE':'#eda899'}
INK='#163347';BG='#ffffff';CABLE='#a04324';BORDER='#596e78'
width=1320;scale=452/width
class Circuit:
 def __init__(self,fn,title,sub,height,rows,ms=2):
    self.fn=fn;self.h=height;self.title=title;self.sub=sub;self.N={};self.E=[];self.extra=[];self.ms=ms
    self.db={pair(r):r for r in rows};self.dir=OUT/fn.split('_')[0];self.dir.mkdir(exist_ok=True)
    self.base=self.dir/fn;self.notes=[]
 def node(self,key,x,y,label,role='IN',w=164,h=60,real=None):
    assert key not in self.N,key
    typ={'RG':'HC-RG-E' if 'ext' in label.lower() else 'HC-RG-F','PF':'HC-PF-E' if 'ext' in label.lower() else 'HC-PF-F','MN':'MN','MUSCLE':'MUSCLE','RC':'RE','sense':'Ia'}.get(role,'IN')
    sr=real or key
    if role=='sense':
        typ=next(('SN-'+t for t in ['Ia','II','Ib','heel','toe'] if t.lower() in label.lower().split()),'PORT-load')
    elif role=='RC':typ='RC'
    elif role=='port':typ='PORT-load'
    elif role=='IN':
        typ=next((v for q,v in [('V3','IN-V3'),('V0D','IN-V0D'),('CIN','IN-C'),('LBIN','IN-LBIN'),('Ia','IN-IaIN'),('IIX','IN-IIe'),('II_E','IN-IIe'),('IIIN','IN-IIi'),('II_I','IN-IIi'),('IBEXC','IN-Ib+'),('heel','IN-Ib+'),('IBIN','IN-IbIN'),('IbIN','IN-IbIN'),('PF','IN-PF'),('ext','IN-InE'),('InE','IN-InE')] if q in sr),'IN-InF')
    elif role=='PF':
        typ='HC-PF-E' if re.search(r'ext|PF_E|RECT|PF_S[236]',sr) or '-E_' in sr else 'HC-PF-F'
    if role=='PF' and ('PF_S' in sr or 'PF_BI' in sr):typ='PF'
    if sr=='VEST_l':typ='DRIVE'
    self.N[key]=dict(id=key,x=x,y=y,label=label,type=typ,role=role,source_id=real or key,model=dict(kind='physical' if role=='MUSCLE' else 'unresolved'),view=dict(width=w,height=h,fill=PALETTE[role],shape='muscle' if typ=='MUSCLE' else 'box'))
    return key
 def txt(self,x,y,label,sz=30,style='reg',align='center',color=INK):self.extra.append([x,y,label,sz,style,align,color])
 def edge(self,a,b,pa='b',pb='t',pts=None,phys=None,expected=None):
    na,nb=self.N[a],self.N[b]
    def port(p):
        side,f=(p,.5) if isinstance(p,str) else p
        return dict(side=dict(l='left',r='right',t='top',b='bottom')[side],offset=f)
    item=dict(id='e'+str(len(self.E)+1),fromId=a,toId=b,fromPort=port(pa),toPort=port(pb),pts=[dict(x=x,y=y) for x,y in (pts or [])])
    if phys:item.update(kind='physical',map={'quantity':phys},sign='physical')
    else:
        r=self.db[na['source_id'],nb['source_id']]
        syn=chem(r);sign='inh' if r.get('sign') in ['-','inh'] or (not r.get('sign') and syn['reversal_mV']<0) else 'exc'
        assert syn['gmax_uS']>0 and (expected is None or sign==expected),(r,a,b,sign)
        item.update(sign=sign,synapse=syn,gain=syn['gmax_uS'],source_record=r)
        # Give an oblique wire a perpendicular approach at an open synapse.
        if sign=='exc':
            tx,ty=self.pos(b,pb)
            q=item['toPort']['side']
            nx,ny=dict(left=(-1,0),right=(1,0),top=(0,-1),bottom=(0,1))[q]
            sx,sy=pts[-1] if pts else self.pos(a,pa)
            if abs((sx-tx)*ny-(sy-ty)*nx)>1e-6:
                item['pts'].append(dict(x=tx+nx*28,y=ty+ny*28))
    self.E.append(item)
 def pos(self,k,p):
    n=self.N[k]; side,f=(p,.5) if isinstance(p,str) else p
    return (n['x']+n['view']['width']*({'r':1,'l':0}.get(side,f)-.5),n['y']+n['view']['height']*({'b':1,'t':0}.get(side,f)-.5))
 def via(self,a,b,pa,pb,d,axis='y',**kw):
    x,y=self.pos(a,pa);u,v=self.pos(b,pb)
    self.edge(a,b,pa,pb,[(x,d),(u,d)] if axis=='y' else [(d,y),(d,v)],**kw)
 def export(self):
    meta=dict(title=self.title,subtitle=self.sub,height=self.h,labels=self.extra,notes=self.notes)
    obj=project.normalize(dict(schema=project.SCHEMA,title=self.title,clock=dict(dt_ms=self.ms),source={'scope':'Selected pathways for illustration. The complete controller defines cell dynamics and other synapses.'},presentation=dict(style='schematic',paper=meta),nodes=list(self.N.values()),edges=self.E,groups={}))
    f=self.base.with_suffix('.sns.json');write(f,obj);project.validate(json.loads(f.read_text(encoding='utf8')))
    subprocess.run(['node',str(W/'editor.cjs'),str(f)],check=True)
    render(f)
def tag(t,**a):return '<'+t+' '+' '.join(k.replace('_','-')+'="'+str(v)+'"' for k,v in a.items())+'/>'
fonts={'bold':fitz.Font(fontfile='C:/Windows/Fonts/arialbd.ttf'),'reg':fitz.Font(fontfile='C:/Windows/Fonts/arial.ttf')}
def color(s):return tuple(int(s[i:i+2],16)/255 for i in (1,3,5))
def render(f):
 stem=f.name.split('.')[0];dest=f.parent
 data=json.loads(f.read_text(encoding='utf8'));info=data['presentation']['paper'];h=info['height']; N=data['nodes']; E=data['edges']
 geom=json.loads((dest/(stem+'.paths.json')).read_text());assert len(geom['E'])==len(E)
 parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{h}" viewBox="0 0 {width} {h}">',tag('rect',width=width,height=h,fill='white')]
 labels=info['labels'].copy()
 def t(x,y,s,z=30,sty='reg',al='center',col=INK):labels.append([x,y,s,z,sty,al,col])
 def line(x,y,a,b,col=INK,th=3):parts.append(tag('line',x1=x,y1=y,x2=a,y2=b,stroke=col,stroke_width=th))
 def marker(x,y,ux,uy,k,accent=False):
    c=pf_color if accent else CABLE if k=='physical' else '#152c37'
    if k=='inh':parts.append(tag('circle',cx=x-ux*8,cy=y-uy*8,r=8,fill=c));return
    L=24 if k=='physical' else 20; b=12 if k=='physical' else 10
    if k=='exc':
        p=[(x-ux*L,y-uy*L),(x-uy*b,y+ux*b),(x+uy*b,y-ux*b)]
    else:
        p=[(x-ux*1.3,y-uy*1.3),(x-ux*L-uy*b,y-uy*L+ux*b),(x-ux*L+uy*b,y-uy*L-ux*b)]
    parts.append(tag('polygon',points=' '.join(f'{a},{b}' for a,b in p),fill=c if k=='physical' else 'white',stroke=c,stroke_width=3,stroke_linejoin='round'))
 def rule(y):line(8,y,1312,y,'#a9b8c2',2)
 t(8,29,info['title'],37,'bold','left');t(8,76,info['subtitle'],30,'reg','left');rule(111)
 pf_color='#006ba5'
 nodes={n['id']:n for n in N}
 marked={e['id'] for e in E if nodes[e['fromId']]['role']=='PF' and nodes[e['toId']]['type']=='IN-IaIN'}
 for e,g in zip(E,geom['E']):
    points=[(v['x'],v['y']) for v in g['points']]
    for i,((x,y),(u,v)) in enumerate(zip(points,points[1:])):
        dist=math.hypot(u-x,v-y)
        if dist==0:print('zero',stem,e['id'])
        for n in N:
            if n['id'] in (e['fromId'],e['toId']):continue
            if any(abs(x+(u-x)*q/50-n['x'])<n['view']['width']/2+1 and abs(y+(v-y)*q/50-n['y'])<n['view']['height']/2+1 for q in range(51)):
                print('COLLISION',stem,e['fromId'],e['toId'],n['id'])
    k=e['sign'];c=CABLE if k=='physical' else '#1e3744';d=g['svg'][1]['attrs']['d']
    accent=e['id'] in marked
    parts.extend([tag('path',d=d,stroke=cc,stroke_width=th,fill='none') for cc,th in [('white',10),(pf_color if accent else c,4.6 if accent else 5 if k=='physical' else 3.25)]])
    x,y=points[-1];a,b=points[-2];l=math.hypot(x-a,y-b)
    if l<21:print('short',stem,e['fromId'],e['toId'],l)
    marker(x,y,(x-a)/l,(y-b)/l,k,accent)
 for n,g in zip(N,geom['N']):
    x,y=n['x'],n['y'];w=n['view']['width'];hh=n['view']['height']
    if n['role']=='MUSCLE':
        # Tendon tapers and oblique fibers based on sns_icon_geom('BIO').
        a=w/2;b=hh/2
        for side in (-1,1):
            parts.append(tag('polygon',points=' '.join(f'{x+i*a*side},{y+j*b}' for i,j in [(.54,-.29),(.99,-.08),(.99,.08),(.54,.29)]),fill='#dae2e5',stroke=BORDER,stroke_width=2.4))
        R=lambda f:(max(0,1-f*f))**.72
        pts=[(i/30,R(i/30)) for i in range(-30,31)]
        parts.append(tag('polygon',points=' '.join(f'{x+i*a*.72},{y+j*b}' for i,j in pts+[(i,-j) for i,j in pts[::-1]]),fill='#cf6050',stroke='#7c352e',stroke_width=2.5))
        for i in range(-4,4):
            lo=i*.19;hi=lo+.29
            line(x+a*.72*lo,y-b*R(lo)*.82,x+a*.72*hi,y+b*R(hi)*.82,'#f7c4ac',3.4)
        t(x,y+b+25,n['label'],30,'bold');continue
    a=g['attrs'];a.update(stroke='#405867');a['stroke-width']=2.25;a['rx']=hh*.42 if n['role'] in ['sense','MN'] else 10
    parts.append(tag(g['tag'],**a))
    lines=n['label'].split('\n');fs=min(32,(w-16)/max(fonts['bold'].text_length(s,fontsize=1) for s in lines),(hh-8)/(len(lines)*1.05))
    if fs<28:print('small',stem,n['label'],round(fs))
    for i,s in enumerate(lines):t(x,y+(i-(len(lines)-1)/2)*fs*1.07,s,fs,'bold')
 by=h-39;rule(by-41)
 for x,k,lab in [(10,'exc','Excitatory'),(240 if marked else 319,'inh','Inhibitory'),(470 if marked else 605,'physical','Physical signal')]:
    if k=='physical' and not any(e['sign']=='physical' for e in E):
        t(610,by,'Ext. / flx. = extensor / flexor',30,'reg','left');continue
    line(x,by,x+52,by,CABLE if k=='physical' else INK,5 if k=='physical' else 3.2);marker(x+52,by,1,0,k);t(x+70,by,lab,30,'reg','left')
 t(1310,by,'IN = interneuron',30,'reg','right')
 if marked:
    line(770,by,822,by,pf_color,4.6);marker(822,by,1,0,'exc',True)
    t(840,by,'PF to Ia IN',30,'bold','left',pf_color)
 end='</svg>'
 doc=fitz.open();p=doc.new_page(width=width*scale,height=h*scale)
 svg=fitz.open(stream=(''.join(parts)+end).encode(),filetype='svg');b=fitz.open(stream=svg.convert_to_pdf(),filetype='pdf');p.show_pdf_page(p.rect,b,0)
 for name,font in fonts.items():p.insert_font(fontname='font'+name,fontbuffer=font.buffer)
 for x,y,s,z,sty,align,col in labels:
    length=fonts[sty].text_length(s,fontsize=z);left=x-{'left':0,'center':.5,'right':1}[align]*length
    if left<0 or left+length>width:print('OUTSIDE',stem,s)
    p.insert_text((left*scale,(y+.35*z)*scale),s,fontname='font'+sty,fontsize=z*scale,color=color(col))
    parts.append(f'<text x="{left}" y="{y+.35*z}" font-family="Arial" font-weight="{700 if sty=="bold" else 400}" font-size="{z}" fill="{col}">{html.escape(s)}</text>')
 (dest/(stem+'.svg')).write_text(''.join(parts)+end,encoding='utf8')
 doc.subset_fonts();doc.save(dest/(stem+'.pdf'),garbage=4,deflate=True)
 p.get_pixmap(matrix=fitz.Matrix(2.1,2.1)).save(dest/(stem+'.png'))
 desc=[info['title'],info['subtitle'],*info['notes']]
 def alt(key):
    n=next(x for x in N if x['id']==key);label=n['label']
    if n['role'] in ['sense','RC','IN'] and (stem.endswith('_B') or stem.startswith('Knee_')):
        label=('Extensor ' if n['x']<660 else 'Flexor ')+label
    elif stem.endswith('_A'):label+=' ('+n['source_id']+')'
    return label
 desc+=[alt(e['fromId']).replace('\n',' ')+{'inh':' inhibits ','exc':' excites ','physical':' sends '+e.get('map',{}).get('quantity','')+' to '}[e['sign']]+alt(e['toId']).replace('\n',' ')+'.' for e in E]
 (dest/(stem+'_alt.txt')).write_text('\n'.join(desc)+'\n',encoding='utf8')
