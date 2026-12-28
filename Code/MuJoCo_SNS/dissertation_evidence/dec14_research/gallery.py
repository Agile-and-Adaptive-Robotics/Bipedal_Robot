from pathlib import Path
import json,html
import pf_tables
W=Path(__file__).parent
D=W/'Connectomes'
F=[
('W2L','w2l','Bilateral walker','Follow the hip flexor Ia and II signals into the extensor interneurons at the RG, hip PF, and knee PF. The same plantar flexor Ib signal enters these pathways and the heel interneuron. The latter excites the same-side extensor RG, PF, and MNs and inhibits the opposite flexor RG. The toe signal goes only to the same-side plantar flexor MN. In the knee panel, group Ib excites the corresponding MN. The original source calls the Ia receptor “Ia IN” and its interneuron “Ia”. The drawing labels each by function.'),
('W2Lvar','w2lvar','Gait2392 · Prescribed sensory input · Fit D','The flexor and extensor RG neurons drive the hip and knee PF pairs. The motor example follows both hip and knee contributions to one pair of antagonist muscles. The inhibitory Ib branch is shown here. A parallel excitatory Ib route to the vastus medialis MN also exists in the source table.'),
('s3k','s3k','Gait2392 · Prescribed sensory input · Fit D','Two extensor and two flexor PF channels share a pair of interneurons. The E1 channel drives both knee MNs in this example. Ia inhibition reaches the opposing MN directly. This fit includes additional neurons relative to the 410-neuron reference.'),
('syn6','syn6','Gait2392 · Prescribed sensory input · Fit D','Six PF channels distribute the two RG outputs. Both RG neurons excite S5. S1 and S4 contribute to both knee MNs. The three VM afferents have different sets of PF targets. The motor panel shows the inhibitory Ib route. A second excitatory Ib route to the VM motor neuron is in the source table.'),
('BiW2Lvar+','biw2lvarplus_pelvic','Gait2392 · Pelvic lift','Follow hip flexion and knee extension into the rectus femoris channel. The hamstring channel receives the complementary combination. Panel B shows reciprocal inhibition and the return from Renshaw cells during the pelvic-lift trial. The fit D and torso-lift configurations have separate connection tables. The archived pelvic-lift table omits the presynaptic voltage limits.'),
('robot2372','robot2372','BPA model · Reduced pelvic lift','Heel contact excites the extensor RG and inhibits the flexor RG. Toe contact also excites the extensor RG. A knee load pathway reaches the RG through two interneurons. The PF layer receives rhythmic drive. Direct sensory input to PF is absent. The motor panel also shows the vestibular signal.'),
('AARL-biped-model','aarl','AARL biped model · Pneumatic placement · Y7','Heel and toe contact reach the RG. This configuration lacks the robot2372 load return to the RG and direct sensory input to PF. In Y7 the torque controller cancels the net synaptic current at the motor neurons before applying its own current. Panel B shows the neural connections, so it cannot establish how much each pathway contributed to the motion.'),
('Knee','knee','Gait2392 · Right knee · SNS-Simscape','Each panel shows the same pair of muscles and MNs. The simulated circuit combines all three pathways. Group II responds to fiber length. Ia responds to length and velocity. The force-sensitive Ib input inhibits the MN of its own muscle through an interneuron. The two Ib interneurons inhibit one another. This is a different circuit from the bilateral walker.')]
s="""<!doctype html><html lang=en><meta charset=utf-8><meta name=viewport content="width=device-width,initial-scale=1"><title>Neural circuits | Chapter 6</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;padding:0 3vw 70px;max-width:1730px;color:#142e3d;font:17px/1.54 system-ui;background:#f7f9fa}header{padding:2.6em 0 1.2em}h1,h2,h3{margin:0;line-height:1.2}h1{font-size:clamp(32px,4vw,54px);letter-spacing:-.035em}h2{font-size:32px}section{border-top:2px solid #274c5a;padding:32px 0 54px;scroll-margin:85px}p{max-width:94ch;margin:.75em 0}small{color:#24665f;font-weight:700;letter-spacing:.02em}nav{display:flex;flex-wrap:wrap;gap:6px;position:sticky;top:0;background:#f7f9fa;padding:10px 0 14px;z-index:10}nav a{background:#17394a;color:white;padding:6px 13px;border-radius:5px;text-decoration:none;font-weight:600}a{color:#05665e;text-underline-offset:.18em}a:hover{color:#b34220}nav a:hover{background:#0a746a;color:white}.grid{display:grid;grid-template-columns:1fr 1fr;gap:1.3vw;align-items:start}article{background:white;padding:17px;border:1px solid #cfdcdf;border-radius:9px;min-width:0}article img{width:100%;display:block;margin:1em 0}.links{display:flex;gap:13px;flex-wrap:wrap;font-size:.93em}.links a{font-weight:600}summary{cursor:pointer;color:#065452}pre{white-space:pre-wrap;font:15px/1.4 system-ui}details{max-width:1040px;margin-top:1em}li{padding:.25em 0}@media(max-width:930px){.grid{grid-template-columns:1fr}nav{position:static}article{margin:8px 0}}@media print{nav{display:none}section{break-before:page}.grid{display:block}article{break-inside:avoid}article img{max-height:78vh;object-fit:contain}}
</style><header><small>CHAPTER 6 &nbsp; / &nbsp; CIRCUIT DRAWINGS</small><h1>From rhythm generation to muscle force</h1>
<p>Select a controller to follow its sensory pathways into the rhythm generator (RG), pattern formation (PF) neurons, and motor neurons (MNs). Open a drawing at full size by selecting the image. Each pair shows a representative set of connections in one simulation.</p>
<details><summary>How to read and reuse these drawings</summary>
<p>The wide end of an open triangle touches the neuron that receives excitation. A filled circle marks inhibition. Blue lines trace PF inputs to Ia inhibitory interneurons. Thick orange arrows trace a motor command or a physical measurement. A small bridge marks a crossing without a connection. A repeated neuron label in the same layer can identify a single neuron drawn more than once. The source ID distinguishes neurons across layers.</p>
<p>VM denotes vastus medialis, BF short the short head of biceps femoris, RF rectus femoris, and SM semimembranosus. IN denotes an interneuron and CIN a commissural interneuron. The extensor and flexor labels refer to the action at the knee in the motor panel.</p>
<p>In the three prescribed-input simulations the sensory recordings are fixed. Changing the drawn motor output would not alter those recordings. In the mechanical trials the muscle paths identify the measured quantities. An arrow alone cannot establish that the synapse was active during any particular movement.</p>
<p>Open an editable .sns.json file in the desktop Connectome Editor. Use the vector PDF or SVG for publication. The print version enlarges the terminals and draws the muscle fibers. The projects contain selected pathways and repeated views of some neurons. They are visual explanations. Use the complete network and the simulation settings to run a model.</p>
<a href="../netdata/README.md">Model sources and trial identities</a> · <a href="audit.json">Connection audit</a></details></header>"""
def display(d):return d.replace('-',' ')
paths=pf_tables.pathways()
s=s.replace('</style><header>','</style>'+pf_tables.styles+'<header>')
s+='<nav>'+''.join(f'<a href="#{k}">{display(k)}</a>' for k,*_ in F)+'</nav>'+pf_tables.overview()
for k,base,t,p in F:
    knee=base=='knee'
    s+=f'<section id="{k}"><small>{t}</small><h2>{display(k)}</h2><p>{p}</p>'
    link='../knee/synapses.csv' if knee else '../netdata/'+base+'.csv'
    s+=f'<p class=links><a href="{link}">Full synapse table</a>'
    if knee:s+='<a href="../knee/README.md">Methods and results</a><a href="../knee/knee_replay.zip">MATLAB files</a><a href="../knee/knee_mechanical_stretch.pdf">Mechanical perturbation</a>'
    s+='</p><div class=grid>'
    for lab,b in ([(k+'/Knee_reflexes','Reflex pathways'),('../knee/knee_reflex_responses','Sensory stimulation')] if knee else [(k+'/'+k+'_A','A &nbsp; Rhythm and sensory feedback'),(k+'/'+k+'_B','B &nbsp; Pattern formation and motor output')]):
        a=(D/(lab+'_alt.txt')).read_text(encoding='utf8')
        s+=f'<article><h3>{b}</h3><a href="{lab}.pdf"><img src="{lab}.png" alt="{html.escape(a.splitlines()[0])}"></a><div class=links>'
        for ext,name in [('.pdf','Vector PDF'),('.svg','SVG'),('.png','PNG'),('.sns.json','Editor project'),('_alt.txt','Text description')]:
            if (D/(lab+ext)).exists():s+=f'<a href="{lab+ext}">{name}</a>'
        s+='</div>'
        if lab.endswith('_B') or lab.endswith('Knee_reflexes'):s+=pf_tables.panel(k,paths)
        s+='<details><summary>Read the pathways</summary><pre>'+html.escape(a)+'</pre></details></article>'
    s+='</div></section>'
(D/'index.html').write_text(s+'</html>',encoding='utf8')
