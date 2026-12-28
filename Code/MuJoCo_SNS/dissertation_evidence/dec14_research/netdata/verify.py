from extract import W, read, sha
from pathlib import Path
import csv,json
ctl=Path('D:/Users/Ben Bolen/ControllerTraining_20261104/four_muscle_refit')
sp=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal')
results={}
for t,names in [('w2lvar',892),('hunt',1029),('syn6',798),('s3k',420),('aarl',262),('robot2372',264)]:
    name='biw2lvarplus' if t=='hunt' else t
    meta=read(W/(name+'_source.json'))
    rows=list(csv.DictReader((W/(name+'.csv')).open()))
    nodes=(W/(name+'_names.txt')).read_text().splitlines()
    assert len(nodes)==len(set(nodes))==names==meta['populations']
    keys={(r['source'],r['target']):r for r in rows}
    assert len(rows)==len(keys)==meta['nonzero_or_conditional_synapses']
    assert all((r['source'] in nodes and r['target'] in nodes and float(r['max_uS'])>0 and float(r['reversal_mV'])=={'+':8.,'-':-5.}[r['sign']]) for r in rows)
    assert all(sha(p)==h for p,h in meta['sources'].items())
    rec=dict(neurons=names,nonzero=len(keys))
    results[name]=rec
    if t in ('aarl','robot2372'):
        assert not any(a.startswith(('Ia_','II_','Ib_','HEEL_','TOE_')) and b.startswith('PF_')for a,b in keys)
        assert len(read(W/(name+'_ports.json')))==(230 if t=='aarl' else 234)
        continue
    d=ctl/t
    static=read(d/'STATIC_CHECK.json')
    central={}
    for kind in ['Ia','II','Ib']:
        for layer in ['PF','RG']:
            k=kind+'_'+layer
            central[k]=sum(a.startswith(kind+'_')and b.startswith(layer+'_') and e['modulation'].startswith('scaled by alpha') for (a,b),e in keys.items())
    assert central==static['central_coverage'],(t,central,static['central_coverage'])
    rec.update(central_coverage=central,static_total=static['chemical_slots'])
    sources=read(d/'SOURCE_HASHES.json')
    checked=[];skipped=[]
    for p,h in sources.items():
        f=Path(p)
        if f.suffix=='.py':f=d/'source_snapshot'/f.relative_to(sp)
        if f.exists() and sha(f)==h:checked.append(str(f))
        else:skipped.append(str(f))
    rec.update(matching_reference_hashes=checked,missing_or_nonmatching_hashes=skipped)
    print(t, 'hashes',len(checked),skipped)
    for which in 'ABCD':
        r=read(d/'training'/which/'FINAL.json')
        diag=r['best']['diagnostics']
        rec[which]={k:diag[k]for k in ('rg_period_s','mn_peak_rmse','mn_command_rmse')if k in diag}
    print(rec['D'])
(W/'verification.json').write_text(json.dumps(results,indent=2))
