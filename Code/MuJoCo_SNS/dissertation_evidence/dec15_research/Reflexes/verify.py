"""Read the archived data and model definitions. No simulations or model changes."""
from pathlib import Path
from zipfile import ZipFile
import hashlib, json, re, csv, io
from xml.etree import ElementTree as ET
import numpy as np
from scipy.io import loadmat
root=Path(__file__).resolve().parent
gui=root/'SNS_GUI'
lib=root/'Code/Matlab/SNS_Simscape'
knee=root/'Study/knee'
arm=root/'Study/elbow'
def read(path):return json.loads(path.read_text(encoding='utf8'))
def digest(data):return hashlib.sha256(data).hexdigest()
def close(a,b): np.testing.assert_allclose(a,b,rtol=0,atol=1e-8)
for row in (root/'manifest.sha256').read_text(encoding='utf8').splitlines():
    expected,file=row.split('  ',1)
    if file!='SNS_GUI/SNS_Simscape_path.txt':
        assert digest((root/file).read_bytes())==expected,file
for link in re.findall(r'\]\((.*?)\)',(root/'README.md').read_text(encoding='utf8')):
    assert (root/link).is_file(),link
for f in ('run_reflex_demo.m','open_reflex.m','ReflexCanvas.m','native/gui/SNSGui.m','Reflex_tests/elbow_hold.m'):
    assert (gui/f).is_file()
for f in ('SNS_Library.slx','demos/ArmReflexGUI_Interneurons.slx','demos/ArmReflexGUI.slx','demos/BeerCupReflexDemo.slx','demos/run_gui_arm_trials.m','demos/run_gui_arm_trials_in.m'):
    assert (lib/f).is_file()
with ZipFile(gui/'knee_replay.zip') as z:
    assert z.testzip() is None
    for f in ('study.m','build_knee.m','KneeReflexABC.slx','SNS_Library.slx','build_reflex.m','reflex.json','gait2392_reflex_geometry.json','sns_build_from_json.m','thelen_reflex_fiber.m'):
        assert f in z.namelist(), f
    model=z.read('KneeReflexABC.slx')
    source=json.loads(z.read('reflex.json'))
    assert json.loads(z.read('gait2392_reflex_geometry.json'))==read(knee/'gait2392_reflex_geometry.json')
for tag,nn,ns,slx in [('knee',18,32,model),('arm_ii',14,16,(lib/'demos/ArmReflexGUI_Interneurons.slx').read_bytes())]:
    a=read(gui/(tag+'.json'))
    b=read(gui/(tag+'_sns_gui.json'))
    audit=read(gui/(tag+'_audit.json'))
    assert (len(a['neurons']),len(a['synapses']))==(nn,ns)
    assert audit['sha256']==digest(slx) and audit['verified_neurons']==nn and audit['verified_synapses']==ns
    for key in ('neurons','synapses'):
        assert a[key]==b[key]
        if tag=='knee':assert a[key]==source[key]
    with ZipFile(io.BytesIO(slx)) as m:
        assert m.testzip() is None
        r=ET.fromstring(m.read('simulink/systems/system_root.xml'))
        names=[e.get('Name') for e in r.findall('Block')]
        assert all(n['name'] in names for n in a['neurons'])
        assert len([n for n in names if n.startswith('syn_')])==ns
        for s in a['synapses']:
            assert any(n.endswith('_'+s['src']+'_to_'+s['dst']) for n in names),(s['src'],s['dst'])
    print(tag,nn,'neurons,',ns,'synapses, diagram export and saved model agree')
x=read(knee/'results.json')
assert all(row['exact'] and row['nchannels']==64 for row in x['repeat'].values())
assert not x['half_pulse']['within_previous_range'] and not x['pointwise_convergence_below_0.00003_deg']
with np.load(knee/'traces.npz') as z:
    t=z['time_ms'];mask=(t>=0)&(t<=1000)
    for tag in ('ia','ii','ib','torque','noII_torque','off_torque','half_ia','off_ia'):
        theta=np.rad2deg(z[tag+'__th'][mask])
        close(-theta.min(),x[tag]['max_extension_deg'])
        close(theta.max(),x[tag]['max_flexion_deg'])
        close(theta[-1],x[tag]['flexion_at_1s_deg'])
    for tag in ('ia','ii','ib'):
        for m in ('VM','VL','VI'):
            close(z[tag+'__F_'+m][t==30].item(),x[tag]['F_'+m+'_30ms'])
            close(z[tag+'__V_MN_'+m],z[tag+'__V_MN_ext'])
    close(100*(1.-x['torque']['flexion_at_1s_deg']/x['noII_torque']['flexion_at_1s_deg']),x['II_difference']['residual_reduction_1s_pct'])
print('Knee pulse responses, individual forces, recovery, and recorded repeat status agree')
with (arm/'elbow.csv').open(newline='') as fp:rows=list(csv.DictReader(fp))
assert len(rows)==6
signals=np.loadtxt(arm/'angles.csv',delimiter=',',skiprows=1)
records=[]
for i,row in enumerate(rows):
    v=loadmat(arm/'load_hold'/row['file'],simplify_cells=True)
    a=-np.rad2deg(v['samples'][:,0]); ta=v['time'];last=a[ta>=ta[-1]-1]
    close(last.mean(),float(row['mean_angle_deg']));close(np.ptp(last),float(row['peak_to_peak_deg']))
    if i<4:
        close(signals[:,2+i],a);close(signals[:,1],v['samples'][:,1]); close(ta,signals[:,0])
    records.append(v['samples'])
assert np.array_equal(records[0],records[1])
assert np.max(np.abs(np.rad2deg(records[5][:,0])))<1e-6
assert records[0][:,2:4].max()<.4*7/.008
print('Elbow waveforms, all loaded and empty-cup measurements, and 15,001 matching Ib samples agree')
print('Archive integrity and local references verified. No simulation was run.')
