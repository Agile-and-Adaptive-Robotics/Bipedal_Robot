from pathlib import Path
import json,csv,sys,os
root=Path(__file__).parent
os.chdir(root)
sys.path.insert(0,str(root))
if os.name=='nt':
    dlls=os.add_dll_directory(str(Path(os.environ.get("CONDA_PREFIX","D:/Anaconda/envs/myo"))/"Library/bin"))
from extract_gait2392_reflex_geometry import extract
source=Path('D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim')
geo=root/'gait2392_reflex_geometry.json'
extract(source,geo)
j=json.loads(geo.read_text())
assert j['source_sha256']=='477fffd1ee9cfbcb9d4c20c6b0fe6baf0958e6a640e7df7166b45156cf8cf5f2'
forces={r['muscle']:r['force_N'] for r in j['opensim_equilibria'] if r['angle']==45 and r['activation']==.12}
assert len(forces)==4
x=json.loads((root/'original_pair.json').read_text())
M=['MN_VM','MN_VL','MN_VI']
n=[];s=[]
for row in x['neurons']:
    n.extend([dict(row,name=m) for m in M] if row['name']=='MN_ext' else [row])
ib=sum(min(10,v*.020) for k,v in forces.items() if k.startswith('vas_'))/3
for row in x['synapses']:
    assert row['src']!='MN_ext'
    if row['src']=='SN_Ib_ext':
        row['ThrPre_mV']=-52+ib/.4-.5
    s.extend([dict(row,dst=m) for m in M] if row['dst']=='MN_ext' else [row])
assert len(n)==18 and len(s)==32
(root/'reflex.json').write_text(json.dumps(dict(neurons=n,synapses=s,inputs=[]),indent=2))
with (root/'synapses.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=s[0]);w.writeheader();w.writerows(s)
print(forces,ib, sum(v*j['muscles'][k]['length_gradient_m_per_rad'][45] for k,v in forces.items()))
