from paths_local import *
import numpy as np,mujoco
from layout import verify
import html
import xml.etree.ElementTree as ET
import csv
def link(p,label=None):
 p=Path(p)
 assert p.exists(),p
 return f'<a href="{p.resolve().as_uri()}">{html.escape(label or p.name)}</a>'
sheets=[]
for k in ['robot2372','AARL_Y7']:
 doc=out/(k+'.sns.json')
 j=read(doc)
 stats=read(here/(k+'_check.json'))
 assert stats['project_sha256']==digest(doc)
 assert all(stats[f]==val for f,val in verify(j,k).items())
 assert all(Path(p).is_file() and digest(Path(p))==h for p,h in j['source'].items())
 assert all((out/('Open_'+k+'.cmd')).exists() and (out/(k+ext)).exists() for ext in ('.html','.png'))
 svgs=list((out/'editor_exports').glob(k+'*.svg'))
 assert len(svgs)==3
 for f in svgs:ET.parse(f)
 sheets.append(stats)
print(sheets)
save(out/'project_check.json',dict(zip(('robot2372','AARL_Y7'),sheets)))
d=read(out/'foot_check.json')
m=mujoco.MjModel.from_xml_path(str(xml))
assert m.opt.disableflags==0
d['disabled_flags']=int(m.opt.disableflags)
d['equality_constraints']=[m.equality(i).name for i in range(m.neq)]
assert set(d['equality_constraints'])=={'knee_loop_l','knee_loop_r'}
a=np.load(d['archive'])
t=a['time']
assert np.allclose(np.diff(t),.002)
start,stop=read(y7/'summary.json')['scored_s']
d['scored_interval_s']=[start,stop]
tr=[]
for row in d['joints']:
 name=row['name']
 v=np.degrees(a['qpos'][:,m.joint(name).qposadr[0]])
 assert np.ptp(v)>0 and row['minimum_deg']==v.min()
 if row['range_deg']:
  lo=row['range_deg'][0]
  row['minimum_time_s']=float(t[v.argmin()])
  row['below_scored']=int(((t>=start)&(t<stop)&(v<lo)).sum())
  row['max_undershoot_deg']=float(lo-v.min())
for i,title in enumerate(['Ankle flexion and extension','Subtalar rotation','Toe base (MTP)']):
 vals=[f"{row['minimum_deg']:.1f}° to {row['maximum_deg']:.1f}°" for row in (d['joints'][i],d['joints'][i+3])]
 tr.append('<tr><td>'+title+'</td><td>'+'</td><td>'.join(vals)+'</td><td>'+('−15° to +60°' if i==2 else 'No angle limit enabled')+'</td></tr>')
save(out/'foot_check.json',d)
l,r=d['joints'][5],d['joints'][2]
print(l,r)
with (out/'toe_angles.csv').open('w',newline='',encoding='ascii') as f:
 w=csv.writer(f);w.writerow(['time_s','mtp_r_deg','mtp_l_deg','lower_limit_deg','scored_interval'])
 vr,vl=[np.degrees(a['qpos'][:,m.joint('mtp_'+s).qposadr[0]]) for s in 'rl']
 for i,ts in enumerate(t):w.writerow([f'{ts:.3f}',vr[i],vl[i],-15,int(start<=ts<stop)])
ref=sp.parent/'robotbody_curriculum_reference/selected_reduced_lift.json'
# Each drawing remains a standalone vector document, with local PNG fallbacks.
page=f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>Robot controller drawings and foot motion</title>
<style>body{{margin:36px auto;max-width:1320px;padding:0 28px;font:18px/1.5 Arial;color:#15334a}}h1,h2{{line-height:1.2}}h2{{border-top:2px solid #bdd4d7;padding-top:22px;margin-top:34px}}p{{max-width:1050px}}a{{color:#006565}}table{{border-collapse:collapse;width:100%}}td,th{{padding:9px 12px;text-align:left;border-bottom:1px solid #c1dadd}}th{{background:#ecf4f3}}img{{max-width:100%;height:auto}}.note{{border-left:5px solid #cc8430;padding:14px 22px;background:#fff7ed}} code{{font-size:16px}}nav a{{margin-right:24px}}</style>
<h1>Robot controllers and AARL foot motion</h1>
<nav><a href="#robot">54-route robotbody</a><a href="#aarl">AARL biped</a><a href="#foot">Foot motion</a></nav>
<p>Both controllers have a rhythm generator (RG) and pattern formation (PF) on each side. The RG sets timing in both. The difference is who sets muscle recruitment.</p>
<p>To edit a drawing, double-click its <code>Open_*.cmd</code> file in this folder. Double-click a module to inspect the neurons. Press F4 or Esc to return. Use Save As to keep the original. The editor displays the circuit. The original runners implement its ionic currents and external control laws.</p>
<h2 id="robot">54-route robotbody</h2>
<p>I interpreted “robot2372” as the mirrored robotbody controlled by {link(sp.parent/'robotbody_curriculum.py','NeuralControl')}. The {link(sp.parent/'run_robotbody_bpa.py','model loader')} uses <code>gait2392_robot_cvt3.xml</code>. The {link(ref,'selected Stage 5 parameters')} specify reduced lift. This circuit supplies the pressure commands through its motor neurons.</p>
<a href="robot2372.html">Enlarge drawing</a> · <a href="robot2372.sns.json">Project file</a> · <code>Open_robot2372.cmd</code>
<a href="robot2372.html"><img src="robot2372.png" alt="Bilateral spinal network with RG, PF, sensory, and motor neuron modules."></a>
<h2 id="aarl">AARL biped, AH001, Y7</h2>
<p>The {link(y7/'cad_physical_allocator.py','Y7 controller')} uses the difference between flexor and extensor RG voltages to detect phase changes. Its <code>motor_target_current</code> function compensates the instantaneous synaptic input at each motor neuron and steers its voltage to an externally allocated target. The {link(y7/'native_joint.py','pneumatic muscle interface')} uses those motor commands. This distinction matters when interpreting the 52 PF-to-MN synapses per leg.</p>
<a href="AARL_Y7.html">Enlarge drawing</a> · <a href="AARL_Y7.sns.json">Project file</a> · <code>Open_AARL_Y7.cmd</code>
<a href="AARL_Y7.html"><img src="AARL_Y7.png" alt="Bilateral Y7 circuit and the external torque allocation path to the motor neurons."></a>
<h2 id="foot">Foot motion in the saved Y7 trial</h2>
<p>The earlier {link(d['old_model'])} lacks these six hinges. The December 11 trial identifies {link(xml)}. Its SHA-256 matches the {link(d['model_record'],'run record')}. The model has two knee loop constraints, no foot welds, and joint limits enabled globally. All six angles changed in the 14,000 saved samples at 2 ms intervals.</p>
<table><tr><th>Joint</th><th>Right, observed</th><th>Left, observed</th><th>Model setting</th></tr>{''.join(tr)}</table>
<p class="note"><strong>Both toe joints passed the lower limit.</strong> The right reached {r['minimum_deg']:.1f}° at {r['minimum_time_s']:.3f} s and the left reached {l['minimum_deg']:.1f}° at {l['minimum_time_s']:.3f} s. Across all 28 s, {r['below']} right and {l['below']} left samples were below −15°. The scored interval from 16 to 28 s contained {r['below_scored']} right and {l['below_scored']} left samples below that limit. These are sample counts, not separate events. The cause remains unresolved.</p>
<p><a href="toe_angles.csv">Toe angles by time</a> · <a href="foot_check.json">Joint results and hashes</a> · {link(d['archive'],'Full position data')} · {link(y7/'summary.json','Scoring interval')}</p>
<h2>What was checked</h2><p>Connectome Editor exported each overview and both right-side details. Each reopened project matched its compiled source for neuron identity, membrane parameters, synapse endpoints, maximum conductance, reversal, threshold, saturation, and external input assignments. The counts include all neurons and only nonzero entries in the compiled synapse matrix. The source declares 724 connections for the robotbody and 672 for Y7. The nonzero counts are 704 and 650. A drawn connection can be present even when a controller supplies zero input or compensates its current.</p>
<p>Both projects use the existing desktop editor with a separate PySide6 6.8.3 installation. The Y7 builder and parameter files match its {link(origin,'executed-source record')}. No training, new physics trials, or changes to either controller were performed.</p>
<p><a href="project_check.json">Project checks</a> · <a href="CHECKPOINT.md">Checkpoint</a> · {link(here,'Drawing scripts')}</p></html>"""
(out/'index.html').write_text(page,encoding='utf8')
checkpoint('Checked final project hashes against both reopened graphs, reviewed the drawings, and checked the Y7 joint constraints and scored interval. See index.html, foot_check.json, and toe_angles.csv. Both minimum toe angles occurred during scoring. No work on the pending eight steps.')

