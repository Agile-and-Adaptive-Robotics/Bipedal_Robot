from paths_local import *
import html
keys=['robot2372','AARL_Y7']
style="""
* {box-sizing:border-box} html,body {margin:0;background:#fff;color:#142f40;font-family:Arial,sans-serif}
.sheet {width:1640px;padding:34px 46px 32px}
header,.row,.aside {display:flex;align-items:center;justify-content:space-between}
header {border-bottom:2px solid #b5ccd3;padding-bottom:19px}
h1 {font-size:43px;letter-spacing:-1px;margin:5px 0 0} h2 {font-size:23px;margin:0 0 3px} .kicker {font-size:17px;letter-spacing:2px;font-weight:bold;color:#126f6e} 
.count {font-size:29px;font-weight:bold;line-height:1.3} .met {font-size:18px;text-align:right;color:#274a60;line-height:1.6}
.graph {width:100%;margin:13px 0 0} svg {display:block;width:100%;height:auto}
.legend {display:flex;justify-content:space-between;align-items:center;font-size:19px;font-weight:500;padding:12px 10px 15px;color:#2c4859}
.legend span{display:flex;align-items:center} .legend svg{height:20px;width:50px;margin-right:6px}
.aside {padding:17px 24px;background:#eaf3f6;border-left:6px solid #167578;gap:25px}
.aside .left{font-size:20px;min-width:215px;font-weight:bold;color:#125d60}
.aside .right{flex:1;font-size:21px;line-height:1.38}
.row {gap:38px;align-items:flex-start;margin-top:23px} .row>div{flex:1} .row>div+div{flex:1.34;border-left:1px solid #a7bbc7;padding-left:35px}
.sub {font-size:18px;color:#355469;margin:7px 0 14px;line-height:1.25} .cell svg {margin:auto;width:100%;height:254px} .foot {border-top:1px solid #c8d7de;padding-top:15px;margin-top:18px;font-size:18px;line-height:1.4;color:#315166}
"""
def card(k):
 cad=k==keys[1]
 stats=read(here/(k+'_check.json'))
 family='AARL biped' if cad else '54-route robotbody'
 header='AH001 &nbsp; / &nbsp; Y7 &nbsp; / &nbsp; ARTICULATED FEET' if cad else 'STAGE 5 &nbsp; / &nbsp; 50.47% BODY-WEIGHT LIFT'
 title=family+' &nbsp;·&nbsp; '+('Hybrid control' if cad else 'SpinalNetwork')
 def svg(extra):
  s=(out/'editor_exports'/(k+extra+'.svg')).read_text(encoding='utf8')
  return s.replace('id="world"','id="world'+extra+'"')
 blurb=('The RG flexor–extensor voltage difference sets swing timing. A torque allocator selects muscle targets. An applied current cancels the incoming synaptic current at each MN and drives it toward its target, so the PF connections below the RG do not set recruitment directly.' if cad else 'Each motor neuron combines PF, postural, and sensory currents with its standing bias. Its voltage sets a valve target from 0 to 620 kPa. The 54 motor outputs control 54 routes. Several pneumatic muscles can share a route.')
 footer=('The foot input module contains heel, toe, and load cells. Y7 uses heel and toe feedback. Its load interneuron has no outgoing synapse to the RG. The allocator operates outside the synaptic diagram.' if cad else 'The foot input module contains heel, toe, and load cells. All three project to the RG. The posture and balance module includes a pair of vestibular cells. The drawing uses the selected reduced-lift configuration of the mirrored Gait2392 robotbody.')
 body=f"""<main class="sheet">
 <header><div><div class="kicker">{header}</div><h1>{title}</h1></div>
 <div class="met"><div class="count">{stats['cells']} neurons &nbsp; · &nbsp; {stats['nonzero_synapses']} synapses</div>
 Nonspiking &nbsp; / &nbsp; 2 ms step &nbsp; / &nbsp; {stats['port_bindings']} external input ports</div></header>
 <div class="graph">{svg('')}</div>
 <div class="legend">
 <span><svg viewBox="0 0 50 20"><path d="M0 10 H30 M30 10 L46 3 V17 Z" stroke="#333" stroke-width="2" fill="white"/></svg>Excitatory</span>
 <span><svg viewBox="0 0 50 20"><path d="M0 10 H43" stroke="#333" stroke-width="2"/><circle cx="41" cy="10" r="6" fill="#333"/></svg>Inhibitory</span>
 <span>×N &nbsp; Synapses sharing a line</span> <span>IN &nbsp; Interneuron</span> <span>MN &nbsp; Motor neuron</span><span>Ia, II, Ib &nbsp; Muscle feedback</span>
 </div>
 <div class="aside"><div class="left">Motor commands</div><div class="right"><strong style="color:#125d60;line-height:1.7">{'RG phase → joint targets → torque allocation → applied MN current → pneumatic muscles' if cad else 'RG rhythm → PF activity → MN voltage → valve pressure target → pneumatic muscles'}</strong><br>{blurb}</div></div>
 <div class="row">
 <div><h2>Right rhythm generator &nbsp;·&nbsp; RG</h2><div class="sub">Extensor (E) and flexor (F) cells inhibit each other through interneurons.</div><div class="cell">{svg('_RG')}</div></div>
 <div><h2>Right pattern formation &nbsp;·&nbsp; PF</h2><div class="sub">Two extensor and two flexor cells receive RG input. Each pair recruits an inhibitory interneuron.</div><div class="cell">{svg('_PF')}</div></div>
 </div><div class="foot"><strong>Reading the circuit.</strong> The open triangle or filled circle touches the receiving cell. The two lower drawings show the internal wiring on the right. The left side has the same arrangement. {footer}</div>
 </main>"""
 return '<!DOCTYPE html><html lang="en"><meta charset="utf-8"><title>'+family+' | Connectome Editor</title><style>'+style+'</style><body>'+body+'</body></html>'
for k in keys:(out/(k+'.html')).write_text(card(k),encoding='utf8')

