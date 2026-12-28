from pathlib import Path
import sys, json
from collections import Counter
sys.path.append("D:/Anaconda/Lib/site-packages")
import pymupdf as pdf
base=Path.home()/'Dissertation_Handoff/Advisor_Scoring/Dec14_Review/Chapter6_Final/Research/Connectomes/W2L'
def read(fn):
    return json.loads(Path(fn).read_text(encoding="utf-8-sig"))
f='W2L_B.sns.json'
x,y=read(base/f),read(f)
for previous,current in zip(x['edges'],y['edges'],strict=True):
    for key in previous.keys()-{'fromPort','toPort','pts'}:
        assert previous[key]==current[key],key
for previous,current in zip(x['nodes'],y['nodes'],strict=True):
    for key in previous.keys()-{'x','y','view'}:
        assert previous[key]==current[key],key
print('W2L',len(y['nodes']), Counter(e['sign'] for e in y['edges']))
for tag in ['arm_ii','knee']:
    j=read(tag+'_sns_gui.json')
    k=read(tag+'_sns_gui_layout.json')
    assert len(k['wires'])==len(j['synapses'])
    assert len(k['neurons'])==len(j['neurons'])
    assert set(k['wires'])=={e['src']+'_to_'+e['dst'] for e in j['synapses']}
    print(tag,len(k['neurons']), Counter('exc' if e['Esyn_mV']>=0 else 'inh' for e in j['synapses']))
    p=pdf.open(tag+'_sns_gui.pdf')
    if tag=='knee':
        assert [len([e for e in j['synapses'] if e['dst']==mn]) for mn in ['MN_VM','MN_VL','MN_VI','MN_flex']]==[5,5,5,5]
        lines=[a for a in p[0].get_drawings() if a['color'] is not None and a['color'][0]<.1 and a['color'][2]<.3]
        for src in ['SN_Ia_ext','II_E_ext','IaIN_flex','II_I_flex','IbIN_ext']:
            wires=[k['wires'][src+'_to_MN_'+key] for key in ['VM','VL','VI']]
            assert all(v[:-2]==wires[0][:-2] for v in wires)
            print(src,'-> VM, VL, VI via',wires[0][-3])
    print(tag, 'effective type sizes at six-inch width', sorted({round(s['size']*432/p[0].rect.width,2) for b in p[0].get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']}))
