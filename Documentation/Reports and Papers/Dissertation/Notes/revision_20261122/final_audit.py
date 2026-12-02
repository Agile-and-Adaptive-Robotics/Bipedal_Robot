from pathlib import Path
import re,json,hashlib,csv,importlib.util,inspect,collections,sys
import numpy as np
import pymupdf as pdf
from scipy.io import loadmat
from pypdf import PdfReader
sys.stdout.reconfigure(encoding='utf-8')
R=Path(r'D:\Github\Bipedal_Robot');D=R/'Documentation/Reports and Papers/Dissertation';W=Path(r'D:\temp\dissertation_revision_20261122');O=D/'Notes/revision_20261122';O.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(n,v):(O/n).write_text(json.dumps(v,indent=2,ensure_ascii=False,default=str),encoding='utf-8')
oldverify=D/'Notes/figure_names_and_overview_20261119/validation_figures/verify.py'
spec=importlib.util.spec_from_file_location('record_verify',oldverify);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
# Reuse the original coordinate comparison; this revision intentionally removes the prediction series.
src=inspect.getsource(m.compare_pdf).replace('    assert min(counts["measured"]) > max(counts["prediction"])\n','')
exec(src,m.__dict__)
checks={}
for kind in ['extensor','flexor']:
    source=json.loads((D/f'Figures/30-torque/Components/validation_review/{kind}_data.json').read_text());s={v['name']:v for v in source['series']}
    p=D/f'Figures/30-torque/{kind}_validation.pdf'
    check=m.compare_pdf(p,panel=(46.5,5.625,418.5,298.875),xlim=(-125,15),ylim=source['ylim'],curves={k:s[k]for k in ['human','design']},points={'measured':s['measured']})
    f=pdf.open(p);text=f[0].get_text();draw=f[0].get_drawings()
    assert 'prediction at measured' not in text.lower()
    assert all(not (d['fill'] and d['fill'][0]>.95 and d['fill'][1]>.7 and d['fill'][2]<.25)for d in draw)
    assert text.count('Measured')==1 and text.count('target')==1 and text.count('620 kPa')==1
    if kind=='extensor':
        mat=loadmat(R/'Code/Matlab/Mesh_Optimization/Results/Vas_Pam_20mm_Result_cam_20261014_0416.mat',variable_names=['predBest','ctxCamBest'],simplify_cells=True)
        assert np.array_equal(s['design']['y'],mat['predBest']['TorqueZ'])
        assert np.array_equal(s['design']['x'],mat['ctxCamBest']['phiD'])
        rows=list(csv.DictReader((oldverify.parent/'extensor_trials.csv').open()))
        assert np.array_equal(s['measured']['y'],[float(row['measured_torque_Nm_RECORD'])for row in rows])
    else:
        initial=json.loads((oldverify.parent/'flexor_data.json').read_text())
        assert source==initial
        human=np.loadtxt(R/'Testing_Data/2022_02_Festo/OpenSim_Bifem_Results.txt',skiprows=7)
        assert np.array_equal(s['human']['x'],human[:,1])and np.array_equal(s['human']['y'],human[:,3])
    check.update(sha256=sha(p),legend_entries=3,yellow_markers=0);checks[kind]=check
save('validation_figure_check.json',checks)
# Verify original geometry survives the marker-only vector repairs.
conservation=[]
for rec in json.loads((O/'figure_label_changes.json').read_text()):
    p=D/'Figures'/rec['file'];old=p.parent/'Deprecated/revision_20261122'/p.name
    a=pdf.open(old);b=pdf.open(p)
    def signature(pg):
        return collections.Counter((d['type'],tuple(str(i)for i in d['items']),str(d['color']),str(d['fill']))for d in pg.get_drawings())
    sa,sb=signature(a[0]),signature(b[0]);missing=sa-sb
    assert not missing,(rec['file'],len(missing))
    conservation.append(dict(file=rec['file'],original_paths=sum(sa.values()),final_paths=sum(sb.values()),missing_paths=0,sha256=sha(p)))
save('vector_path_conservation.json',conservation)
# Labels/captions, includes, and protected files compared with the initial working-tree snapshot.
def chapters(root):return {p.name:p.read_text(encoding='utf-8')for p in root.glob('*.tex')}
before=chapters(W/'before/Final/chapters');after=chapters(D/'Final/chapters')
def figcounts(files):
    text='\n'.join(files.values());return dict(floats=len(re.findall(r'\\begin\{(?:figure|sidewaysfigure)\}',text)),labels=sorted(re.findall(r'\\label\{(fig:[^}]+)\}',text)))
assert figcounts(before)==figcounts(after)
protected={}
for name in ['02-abstract.tex','03-acknowledgments.tex']:
    if name not in before:continue
    assert before[name]==after[name];protected[name]='byte-identical'
# Discover the actual acknowledgments filename as well.
for p in (W/'before/Final/chapters').glob('*acknow*'):
    assert p.read_bytes()==(D/'Final/chapters'/p.name).read_bytes();protected[p.name]='byte-identical'
for p in (D/'Figures/20-muscles').iterdir():
    initial=W/'before/Figures/20-muscles'/p.name
    if p.is_file()and initial.exists():assert sha(p)==sha(initial)
protected['Chapter 3 artwork']='all snapshotted active files byte-identical'
old=before['20-muscles.tex'];new=after['20-muscles.tex']
import difflib
changes=[l for l in difflib.unified_diff(old.splitlines(),new.splitlines())if l.startswith(('+','-'))and not l.startswith(('+++','---'))]
assert sum(l.startswith('+')for l in changes)==5 and sum(l.startswith('-')for l in changes)==5
protected['Chapter 3 source']='adaptation note plus four Sárosi cells only'
includes=[]
for name,text in after.items():
    for match in re.finditer(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',text):
        target=match[1];assert 'Components'not in target,(name,target)
        includes.append(dict(file=name,line=text[:match.start()].count('\n')+1,target=target))
save('source_conservation.json',dict(before=figcounts(before),after=figcounts(after),protected=protected,includes=includes))
# Final PDF destinations and fonts. Check every visible TOC, figure-list, and table-list entry.
path=W/'build_review/main.pdf';doc=pdf.open(path);reader=PdfReader(path);names=reader.named_destinations
def destpage(name):return reader.get_destination_page_number(names[name])if name in names else None
nav={}
for suffix in ['toc','lof','lot']:
    rows=[]
    for line in (W/f'build_review/main.{suffix}').read_text(encoding='utf-8').splitlines():
        if line.startswith(('\\contentsline {subfigure}', '\\contentsline {subtable}')):continue
        match=re.search(r'\}\{([ivxlcdm0-9]+)\}\{([^{}]+)\}',line)
        if not match:continue
        page,anchor=match.groups();a,b=destpage(anchor),destpage('page.'+page)
        rows.append(dict(printed=page,anchor=anchor,leaf=None if a is None else a+1,match=a==b and a is not None))
    nav[suffix]=dict(count=len(rows),mismatches=[r for r in rows if not r['match']])
    assert not nav[suffix]['mismatches'],(suffix,nav[suffix]['mismatches'][:5])
badlinks=[];external=set();internal=0
for leaf,pg in enumerate(reader.pages):
    for annot in pg.get('/Annots',[]):
        item=annot.get_object();action=item.get('/A',{})
        if action.get('/S')=='/GoTo':
            target=action.get('/D');internal+=1
            if isinstance(target,str)and target not in names:badlinks.append(dict(leaf=leaf+1,destination=target))
for pg in doc:
    for l in pg.get_links():
        if l['kind']==pdf.LINK_GOTO:
            if not 0<=l['page']<len(doc):badlinks.append(dict(leaf=pg.number+1,link=l))
        if l['kind']==pdf.LINK_URI:external.add(l['uri'])
assert not badlinks
fontrefs={font[0]:font for pg in doc for font in pg.get_fonts(full=True)};unembedded=[]
for xref,font in fontrefs.items():
    if xref and not doc.extract_font(xref)[3]:unembedded.append(font)
save('pdf_check.json',dict(pdf=str(path),sha256=sha(path),pages=len(doc),navigation=nav,internal_links=internal,invalid_internal_links=badlinks,external_links=sorted(external),fonts=len(fontrefs),unembedded_fonts=unembedded,tagged=reader.trailer['/Root'].get('/MarkInfo'),figure_plot_check=checks))
# Sidecar inventory for all active directly included assets; missing baseline alts remain explicit.
alts=[]
for inc in includes:
    name=inc['target'];matches=[p for p in (D/'Figures').glob('*/'+name)if p.is_file()]
    if not matches and not Path(name).suffix:matches=[p for p in (D/'Figures').glob('*/'+name+'.*')if p.suffix.lower()in['.pdf','.png','.jpg','.eps']]
    for p in matches:
        alts.append(dict(**inc,asset=str(p.relative_to(D)),alt_exists=p.with_suffix('.alt.txt').exists()))
save('alt_inventory.json',alts)
print(json.dumps(dict(pages=len(doc),navigation=nav,internal_links=internal,fonts=len(fontrefs),unembedded=len(unembedded),source_figures=figcounts(after)['floats'],missing_alt_assets=sorted(set(r['asset']for r in alts if not r['alt_exists']))),indent=2))
