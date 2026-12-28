"""Generate an isolated extension of the SNSGui knee demo without modifying repository files."""
from pathlib import Path
import json,shutil,csv,sys
p=Path(__file__).resolve().parent
r=Path(sys.argv[1] if len(sys.argv)>1 else Path.cwd()).resolve()/'Code/Matlab/SNS_Simscape'
d=r/'demos'
for f in ['add_knee_activation.m','add_type_ii_spindle.m','gait2392_reflex_geometry.json','thelen_reflex_fiber.m']:
    shutil.copyfile(d/f,p/f)
for f in ['SNS_Library.slx','sns_build_from_json.m','sns_icon_geom.m','sns_icon_muscle.m']:
    shutil.copyfile(r/f,p/f)
shutil.copyfile(r/'gui/SNSGui.m',p/'SNSGui.m')
shutil.copyfile(r/'results/reflex_validation/biological_knee_response.json',p/'prior_response.json')
geo=json.loads((p/'gait2392_reflex_geometry.json').read_text())
F={i['muscle']:i['force_N'] for i in geo['opensim_equilibria'] if i['angle']==45 and i['activation']==.12}
base=json.loads((r/'results/reflex_validation/biological_knee_circuit.json').read_text())
Ns=base['neurons']; S=[]
def add(src,dst,g,e=0,lo=-45):
    S.append(dict(src=src,dst=dst,g_uS=g,Esyn_mV=e,ThrPre_mV=lo,SlopePre_mV=10))
for side,opp,k in [('ext','flex',.020*F['vas_med_r']),('flex','ext',.0222*F['bifemsh_r'])]:
    for cell in ['SN_II','IaIN','II_E','II_I','IbIN']:
        n=dict(next(i for i in Ns if i['name']=='SN_Ia_ext'),name=cell+'_'+side)
        if cell!='SN_II':
            gr=.0075 if cell in ('IaIN','IbIN') else 0.
            g=(.4+gr*.05)*10/44.
            # Zero net current at -44.5 mV with each input open 5%.
            n['Vrest_mV']=round(-44.5-(g*.05*44.5+gr*.05*(-72+44.5))/.4,4)
            sensor={'IaIN':'Ia','II_E':'II','II_I':'II','IbIN':'Ib'}[cell]
            v=-52+k/.4 if sensor=='Ib' else -44.5
            add('SN_'+sensor+'_'+side,n['name'],g,0,v-.5)
            if gr:add(n['name'],cell+'_'+opp,gr,-72)
        Ns.append(n)
    add('SN_Ia_'+side,'MN_'+side,.009)
    add('IaIN_'+side,'MN_'+opp,.0075,-72)
    add('II_E_'+side,'MN_'+side,.009)
    add('II_I_'+side,'MN_'+opp,.0075,-72)
    add('IbIN_'+side,'MN_'+side,.01,-72)
assert len(S)==22 and len(Ns)==16
(p/'reflex.json').write_text(json.dumps(dict(neurons=Ns,synapses=S,inputs=[]),indent=2))
with (p/'synapses.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(S[0]));wr.writeheader();wr.writerows(S)
def write(fn,t): (p/fn).write_text(t,encoding='utf8')
# Retain mask, parameter and source/destination checks of the SNSGui exporter.
t=(d/'reflex_dirusso_network.m').read_text()
t=t[t.index('app = SNSGui();'):t.index("if strcmp(mode, 'match')\n    for i = 1:numel(D)")]
t=t.replace("14 neuron masks, 16 signed","16 neuron masks, 22 signed").replace(" < 1e-10"," < 1e-9")
t=t.replace("assert(isequal(J.neurons(i), emitted.neurons(i))","assert(isequal(orderfields(J.neurons(i)), orderfields(emitted.neurons(i)))")
t=t.replace("assert(isequal(J.synapses(i), emitted.synapses(i))","assert(isequal(orderfields(J.synapses(i)), orderfields(emitted.synapses(i)))")
u=(d/'reflex_dirusso_network.m').read_text()
write('build_reflex.m',"""function build_reflex(mdl,here,outputFolder)
source=fullfile(here,'reflex.json');
J=jsondecode(fileread(source));
"""+t+'end\n\n'+u[u.index('function values = propertiesOf'):])
t=(d/'reflex_in_voltages.m').read_text().replace('14 cells','16 cells')
t=t.replace("'SN_Ib_ext',","'IbIN_ext', ia, 'IbIN_flex', ia, 'SN_Ib_ext',")
write('reflex_in_voltages.m',t)
t=(d/'reflex_equilibrium_state_in.m').read_text().replace('14','16')
write('reflex_equilibrium_state_in.m',t)
t=(d/'sns_build_biological_knee_in.m').read_text()
t="""function build_knee(outputFolder)
% Di Russo et al. (2023) Fig. 4(a-c) pathways on the existing SNSGui knee.
here=fileparts(mfilename('fullpath'));addpath(here);
if ~isfolder(outputFolder), mkdir(outputFolder); end
mdl='KneeReflexABC'; build_reflex(mdl,here,outputFolder);
"""+t[t.index("load_system('SNS_Library');"):]
t=t.replace("close_system('KneeReflexDemo', 0);","").replace("Ia and type II interneurons","Ia, Ib, and type II interneurons")
t=t.replace("'sensoryPulse', 2,", "'sensoryPulse', 2, 'iiPulse', 0, 'ibPulse', 0, 'flexPulse', 0, 'iiGain', 1,")
t=t.replace("addPulse(mdl, 'FlexionTorque'", """addPulse(mdl, 'TypeIIPulse', 'iiPulse', 'pulseDuration', [10 930]);
addPulse(mdl, 'IbPulse', 'ibPulse', 'pulseDuration', [10 1050]);
addPulse(mdl, 'FlexPulse', 'flexPulse', 'pulseDuration', [10 1170]);
addPulse(mdl, 'FlexionTorque'""")
t=t.replace("'tap'};","'tap'; 'TypeIIPulse', 'stimII'; 'IbPulse','stimIb'; 'FlexPulse','stimFlex'};")
t=t.replace("W(out(iaBlock), [n('SN_Ia') '/1']);","""B('IaFlexInjected', 'simulink/Math Operations/Sum',[408 y 442 y+36],'Inputs','++');
        W(out(iaBlock),'IaFlexInjected/1'); W('FlexPulse/1','IaFlexInjected/2'); W('IaFlexInjected/1',[n('SN_Ia') '/1']);""")
t=t.replace("""    W(out(ibBlock), [n('SN_Ib') '/1']);
    W(out(iiBlock), [n('SN_II') '/1']);""","""    % Clamp feedback at 3 nA for the matched removal of type II dynamics.
    B(n('II_delta'),'simulink/Math Operations/Bias',[365 y+160 395 y+180],'Bias','-3');
    B(n('II_gain'),'simulink/Math Operations/Gain',[406 y+160 454 y+180],'Gain','iiGain');
    B(n('II_base'),'simulink/Math Operations/Bias',[465 y+160 495 y+180],'Bias','3');
    W(out(iiBlock),[n('II_delta') '/1']);W(out(n('II_delta')),[n('II_gain') '/1']);
    W(out(n('II_gain')),[n('II_base') '/1']);
    if i==1
        B('IbInjected','simulink/Math Operations/Sum',[407 y+78 442 y+115],'Inputs','++');
        B('IIInjected','simulink/Math Operations/Sum',[510 y+150 541 y+190],'Inputs','++');
        W(out(ibBlock),'IbInjected/1');W('IbPulse/1','IbInjected/2');W('IbInjected/1',[n('SN_Ib') '/1']);
        W(out(n('II_base')),'IIInjected/1');W('TypeIIPulse/1','IIInjected/2');W('IIInjected/1',[n('SN_II') '/1']);
    else
        W(out(ibBlock),[n('SN_Ib') '/1']);W(out(n('II_base')),[n('SN_II') '/1']);
    end""")
t=t.replace("n('IaIN'), n('V_IaIN');", "n('IbIN'),n('V_IbIN'); n('IaIN'), n('V_IaIN');")
write('build_knee.m',t)
