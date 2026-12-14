"""Consistency checks for the report, without another optimization."""
from check_results import *
import re,ast
def rows(file):
    with (D/file).open(encoding='utf8') as fp:return list(csv.DictReader(fp))
for src in D.glob('*.py'):ast.parse(src.read_text(encoding='utf8'))
for md in ['SUMMARY.md','PACKAGING_PROPOSAL.md','REPRODUCE.md','../SUMMARY.md','../PathAudit/SUMMARY.md','../PathAudit/FRAME_CHECK.md']:
    links=re.findall(r'\]\(([^)]+)\)',(D/md).read_text(encoding='utf8'))
    for dest in links:assert ((D/md).parent/dest).exists(),dest
    print(md,len(links),'valid links')
verified=['../PathAudit/eight_paths_verified','../PathAudit/frame_and_tendon']
for stem in verified+['packaging','cam_path','clearance_and_fit','../PathAudit/all_paths_crosspoints','../PathAudit/signs_guides']:
    assert (D/(stem+'.png')).read_bytes()[:4]==b'\x89PNG' and (D/(stem+'_alt.txt')).stat().st_size>40
for stem in verified+['packaging','cam_path','clearance_and_fit']:assert (D/(stem+'.pdf')).read_bytes()[:4]==b'%PDF'
for sheet in ['installation','leg_comparison','lumbar_mounts']:
    assert 'L0_mm' in rows(sheet+'.csv')[0]
for name,nactive,nmet in [('insertion',108,38),('cable',121,121)]:
    data=rows('../PathAudit/cam_fixed_'+name+'.csv')
    assert len(data)==121 and sum(int(r['met']) for r in data)==nmet
    assert sum(int(r['active']) for r in data)==nactive
    if name=='cable':
        for r in data:
            assert abs(float(r['L_m_m'])-float(r['L0_m'])*(1-float(r['strain'])))<1e-12
            assert float(r['L_mt_m'])==float(r['fixed_length_m'])
    log='cam_fixed_cable_repeat.log' if name=='cable' else 'cam_fixed_repeat.log'
    assert 'Exact fresh MATLAB repeat' in (D/'../PathAudit'/log).read_text()
print('Both fixed-insertion tables, L0, L_m, L_mt, and exact repeat logs verified.')
B=np.load(D/'repaired.npz');C=np.load(D/'repeat_repaired.npz')
assert all(np.array_equal(B[k],C[k]) for k in B.files)
angles=B['knee_deg'];assert np.array_equal(angles,-np.arange(121))
paths=readjs('../PathAudit/paths')
for tag in ('start','optimized'):
    expected={'semimem_r':[2,4],'vas_int_r':[4],'med_gas_r':[3],'tib_post_r':[3],'glut_max_r':[3],'add_mag_r':[3]}
    for key,points in paths.items():
        if not key.startswith(tag+'_') or len(points)<=2 or 'ankle_frame' in key:continue
        assert [i+1 for i in range(1,len(points)) if points[i][0]!=points[i-1][0]]==expected[key[len(tag)+1:]]
labels={k+str(i+1):B[k][:,i] for k in ('cam','semi','calf') for i in range(B[k].shape[1])}
boxes=rows('repaired_boxes.csv')
assert len(boxes)==len(labels)*len(angles)==3146 and len(set((r['name'],r['knee_deg']) for r in boxes))==3146
for r in boxes:
    ends=labels[r['name']][-int(r['knee_deg'])]*1000
    assert np.allclose([float(r[k+'_'+a]) for k in ['low','high'] for a in 'xyz'],np.r_[ends.min(0)-22,ends.max(0)+22],atol=1.e-8,rtol=0)
mounts=rows('repaired_mounts.csv');M=load('stations')['robot'][:,:,-1]
for r in mounts:
    pair=np.array([[float(r[k+a+'_mm']) for a in 'xyz'] for k in ['a','b']])*.001
    if r['frame']=='shank_r':pair=pair@M[:3,:3].T+M[:3,3]
    np.testing.assert_allclose(pair,labels[r['name']][0],atol=1.e-8,rtol=0)
pairs=rows('repaired_pairs.csv')
assert len(pairs)==325
for row in pairs:
    g=distances(labels[row['first']].reshape(-1,6),labels[row['second']].reshape(-1,6))*1000-38
    assert np.isclose(g.min(),float(row['gap_mm'])) and g.min()>=3.199999 and np.isclose(g[-int(row['knee_deg'])],g.min())
surf=rows('repaired_surface.csv')
assert sum(int(s['count']) for s in surf)==26 and min(float(s['worst_gap_bound_mm']) for s in surf)>1.27
d=readjs('mirror_screen')
assert len(d['enter_midplane'])==8 and d['pairs_overlapping']==15 and d['pairs_below_three']==20
assert len(rows('lumbar_angles.csv'))==4331
assert 'fresh repeat exact' in (D/'installation_verify.log').read_text()
install=table('installation_metrics.csv');assert list(install['n_met'])==[195,0] and list(install['n_live'])==[195,175]
assert all(len(rows(k+'_trials.csv'))==465 for k in ('cam','semi','calf'))
assert (D/'repeat_split_trials.csv').read_bytes()==(D/'split_trials.csv').read_bytes()
assert (D/'reopened.json').read_bytes()==(D/'repeat_reopened.json').read_bytes()
print('Verified 26 local axes, 3146 boxes, 325 pair minima, 121 poses, the mirror counts, and reported run sizes.')
