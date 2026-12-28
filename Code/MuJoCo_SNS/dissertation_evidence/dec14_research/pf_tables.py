"""Read the two chemical synapses for each illustrated PF → Ia IN → MN pathway."""
import csv, json, html
from pathlib import Path
W=Path(__file__).parent
A=W/'PF_Ia'
def read(f):
    with f.open(encoding='utf-8-sig', newline='') as fp:return list(csv.DictReader(fp))
def pathways():
    rows=[]
    for key,model,names in [('W2L','w2l',('Knee extensor','Knee flexor')),
                            ('W2Lvar','w2lvar',('Vastus medialis','Biceps femoris, short head')),
                            ('BiW2Lvar+','biw2lvarplus_pelvic',('Rectus femoris','Semimembranosus'))]:
        j=json.loads((W/'Connectomes'/key/(key+'_B.sns.json')).read_text(encoding='utf8'))
        nodes={n['id']:n for n in j['nodes']}
        edges={(e['fromId'],e['toId']):e for e in j['edges']}
        f=W/'netdata'/(model+'.csv')
        source=read(f)
        for i,side in enumerate('EF'):
            target=side+'ia'
            other='FE'[i]+'M'
            (pf,edge),=[(a,e) for (a,b),e in edges.items() if b==target and nodes[a]['role']=='PF']
            inh=edges[target,other]
            assert edge['sign']=='exc' and edge['view']['stroke']=='#006ba5' and inh['sign']=='inh'
            assert edge['gain']==.5
            rows.append(dict(model=key,side='Left',PF_neuron=nodes[pf]['source_id'],Ia_IN_muscle=names[i],
                Ia_IN_source_name=nodes[target]['source_id'],PF_to_Ia_IN_excitatory_uS=edge['gain'],
                inhibited_MN_muscle=names[1-i],MN_source_name=nodes[other]['source_id'],
                Ia_IN_to_MN_inhibitory_uS=inh['gain'],source_csv=f.name,
                PF_to_Ia_IN_row=2+source.index(edge['source_record']),Ia_IN_to_MN_row=2+source.index(inh['source_record'])))
    with (A/'panel_B_inputs.csv').open('w',encoding='utf-8-sig',newline='') as out:
        cw=csv.DictWriter(out,fieldnames=list(rows[0]));cw.writeheader();cw.writerows(rows)
    return rows
styles="""<style>
.pf{color:#005f94;font-weight:700}.pfbox{overflow:auto;margin-top:13px}table{border-collapse:collapse;background:#fff;color:#153748;font-size:16px;line-height:1.36;width:100%}td,th{padding:9px 12px;text-align:left;border-bottom:1px solid #d4dfe2;vertical-align:top}th{background:#e7f1f5;font-weight:650}tr:nth-child(even){background:#f8fafb}td code{color:#194258;font-size:.91em}article .pfbox{margin-top:18px}.pfbox table{font-variant-numeric:tabular-nums}#PF-Ia{padding:18px 0 16px}#PF-Ia details{max-width:1320px;margin:0}#PF-Ia summary{font-size:1.15rem;font-weight:700}</style>"""
def overview():
    table={v['model']:v for v in read(A/'summary.csv')}
    parts=['''<section id="PF-Ia"><details><summary>Which Ia inhibitory interneurons receive PF input?</summary>
<p>Read the blue paths in panel B from the PF neuron to the broad side of each open triangle. The PF neuron excites the Ia inhibitory interneuron. The interneuron inhibits an antagonist motor neuron. Each blue synapse has a maximum conductance of 0.5 µS.</p>
<div class="pfbox"><table><thead><tr><th>Controller</th><th>Ia interneurons</th><th>Direct PF inputs</th><th>Source of excitation or route of inhibition</th></tr></thead><tbody>''']
    for k,text in [
        ('W2L','Each PF neuron excites its own phase of Ia interneuron. Knee PF also drives the ankle interneurons.'),
        ('W2Lvar','The hip or knee flexor PF neuron excites both extensor and flexor Ia interneurons.'),
        ('s3k','Ia afferents inhibit the antagonist MN directly.'),
        ('syn6','Ia afferents excite the interneurons. The optional PF input has zero conductance in fit D.'),
        ('BiW2Lvar+','The knee flexor PF neuron excites both Ia interneurons in the knee example. The two biarticular PF neurons excite the MNs.'),
        ('robot2372','Ia afferents inhibit the antagonist MN directly.'),
        ('AARL-biped-model','Ia afferents inhibit the antagonist MN directly. The torque controller compensates for synaptic current at each MN.'),
        ('W2L108','The native circuit uses separate extensor and flexor PF inputs.'),
        ('Rat134','The two remaining Ia interneurons receive input through biarticular interneurons on the left.')]:
        j=table[k];display=k.replace('-',' ')
        if k not in ('W2L108','Rat134'):display=f'<a href="#{k}">{display}</a>'
        parts.append(f'<tr><td>{display}</td><td>{j["Ia_interneurons"]}</td><td>{j["PF_to_IaIN"]}</td><td>{text}</td></tr>')
    return ''.join(parts)+'''</tbody></table></div><p>Counts cover both sides and include positive maximum conductances. W2Lvar, s3k, and syn6 use fit D. BiW2Lvar+ uses the pelvic-lift configuration. The isolated knee and arm reflex tests have no PF layer.</p>
<p class="links"><a href="../PF_Ia/panel_B_inputs.csv">Six blue inputs and their inhibitory outputs</a><a href="../PF_Ia/pf_to_ia.csv">All PF and biarticular inputs</a><a href="../PF_Ia/summary.csv">Model totals</a><a href="../PF_Ia/README.md">Wiring, saved currents, and sources</a></p></details></section>'''
def panel(key,paths):
    tt=[v for v in paths if v['model']==key]
    if not tt:
        return '<p>'+{'Knee':'Tonic motor drive and sensory feedback act on this isolated reflex circuit. It contains no PF neurons.',
                       'syn6':'Ia afferents excite the Ia interneurons. The saved fit sets the optional PF input to zero.'}.get(key,'The Ia afferent inhibits the antagonist MN directly in this controller. There is no separate Ia inhibitory interneuron.')+'</p>'
    tip={'W2L':'The original table calls the Ia inhibitory interneuron “Ia” and the afferent “Ia IN.” The drawing uses functional names.',
         'W2Lvar':'Both Ia interneurons receive the knee flexor PF signal. The knee extensor PF neuron excites the extensor MN.',
         'BiW2Lvar+':'Both Ia interneurons receive the knee flexor PF signal. The rectus femoris and hamstring PF neurons excite their respective MNs.'}[key]
    cells=''.join(f'<tr><td><code>{v["PF_neuron"]}</code></td><td>{v["Ia_IN_muscle"]}</td><td>{v["inhibited_MN_muscle"]}</td><td>{v["PF_to_Ia_IN_row"]}, {v["Ia_IN_to_MN_row"]}</td></tr>'for v in tt)
    return f'''<div class="pfbox"><b class="pf">PF excitation of the Ia interneurons · 0.5 µS per synapse</b><p>{tip}</p><table><thead><tr><th>PF source</th><th>Ia interneuron</th><th>Inhibited MN</th><th>CSV rows</th></tr></thead><tbody>{cells}</tbody></table></div>
<p>The two row numbers refer to the excitatory and inhibitory synapses, respectively, in <a href="../netdata/{tt[0]['source_csv']}">{tt[0]['source_csv']}</a>. <a href="../PF_Ia/panel_B_inputs.csv">View both conductances</a>.</p>'''
