"""Compare the actual Simulink knee signals with their matched controls."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.io import loadmat
W=Path(__file__).resolve().parent
def load(tag,folder='full'):
    data=loadmat(W/folder/(tag+'.mat'),simplify_cells=True)
    assert not np.any(~np.isfinite(data['samples']))
    assert data['time'][-1]==35
    out=dict(zip(data['signals'],data['samples'].T))
    out['t']=np.round(1000*(data['time']-data['onset']),5)
    ids=['VM','VL','VI']
    # Aggregate outputs for comparisons with the antagonist. Raw values are retained.
    for key in ('V_MN','A','Lfiber'):
        out[key+'_ext']=np.mean([out[key+'_'+m] for m in ids],axis=0)
    for key in ('F','T'):
        out[key+'_ext']=np.sum([out[key+'_'+m] for m in ids],axis=0)
    for m in ids:
        assert np.max(np.abs(out['V_MN_'+m]-out['V_MN_ext']))<1e-8
        assert np.max(np.abs(out['A_'+m]-out['A_ext']))<1e-8
        assert np.all(out['T_'+m]>0)
    assert np.all(out['T_flex']<0)
    for key in ('Ia','II','Ib'):
        assert np.max(abs(out[key+'_ext']-np.mean([out[key+'_'+m] for m in ids],axis=0)))<1e-8
    return out
def diff(tag):
    src=load(tag)
    baseline=next((prefix+'control' for prefix in ['off_','fine_','noII_'] if tag.startswith(prefix)),'control')
    ref=load(baseline)
    assert np.array_equal(src['t'],ref['t'])
    return {k:src[k]-ref[k] if k!='t' else src[k] for k in src}
def analyze(tag):
    d=diff(tag)
    window=(d['t']>=0)&(d['t']<=1000)
    close=(d['t']>=0)&(d['t']<=50)
    at=np.where(d['t']==30)[0][0]
    theta=-np.rad2deg(d['th'][window])
    T=d['t'][window]
    resp={'tag':tag}
    for key in ['V_MN','A','F','V_IaIN','V_II_E','V_II_I','V_IbIN','V_SN_Ia','V_SN_II','V_SN_Ib']:
        for side in ['ext','flex']:
            n=key+'_'+side
            resp[n+'_30ms']=d[n][at]
    for key in ['Lfiber_ext','Ia_ext','II_ext','Ib_ext']:
        s=d[key][close]
        resp[key+'_peak_50ms']=np.max(s)
    resp['max_extension_deg']=np.max(theta)
    resp['ms_to_max_extension']=T[np.argmax(theta)]
    resp['max_flexion_deg']=-np.min(theta)
    resp['ms_to_max_flexion']=T[np.argmin(theta)]
    resp['delta_deg_final']=-np.rad2deg(d['th'][-1])
    resp['flexion_at_1s_deg']=float(-theta[-1])
    resp['min_flex_force_change_first_30ms_N']=float(np.min(d['F_flex'][window&(d['t']<=30)]))
    for key in ['Lfiber_ext','Ia_ext','II_ext','Ib_ext']:
        s=d[key][window]
        resp[key+'_peak_1s']=float(np.max(s))
        resp[key+'_peak_ms']=float(T[np.argmax(s)])
    for k in ('V_MN','A','F','T'):
        for m in ('VM','VL','VI','flex','ext'):
            resp[k+'_'+m+'_30ms']=float(d[k+'_'+m][at])
    return resp
if __name__=='__main__':
 rows=[]
 for tag in ('ia','ii','ib','torque','noII_torque','flex','half_ia','off_ia','off_torque','fine_ia'):
    if not (W/'full'/(tag+'.mat')).exists():continue
    r=analyze(tag);rows.append(r)
    print(tag,*(round(r[k],7) for k in ('V_MN_ext_30ms','V_MN_flex_30ms','max_extension_deg','ms_to_max_extension','max_flexion_deg','ms_to_max_flexion','delta_deg_final')))
 with (W/'metrics.csv').open('w',newline='') as fh:
    if rows:
        wr=csv.DictWriter(fh,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
 repeat={}
 for name in ('control','ia','torque'):
    if (W/'repeat'/(name+'.mat')).exists():
        a,b=load(name),load(name,'repeat')
        repeat[name]=dict(nchannels=len(a)-6, exact=all(np.array_equal(a[k],b[k]) for k in a),max_abs=max(float(abs(a[k]-b[k]).max())for k in a))
        print('repeat',name,repeat[name])
 if len(rows)==10:
    result={r['tag']:r for r in rows}
    for tag in ['ia','ii']:
        assert result[tag]['V_MN_ext_30ms']>0 and result[tag]['V_MN_flex_30ms']<0
    assert result['ib']['V_MN_ext_30ms']<0
    assert abs(result['ia']['max_extension_deg']-result['fine_ia']['max_extension_deg'])<.001
    assert abs(result['off_ia']['max_extension_deg'])<.00001
    delta=-np.rad2deg(diff('torque')['th']-diff('noII_torque')['th'])
    delta_v=diff('torque')['V_MN_ext']-diff('noII_torque')['V_MN_ext']
    print('mechanical pulse with versus without dynamic II')
    result['II_difference']={'max_abs_deg':float(abs(delta).max()),'max_abs_VM_mV':float(abs(delta_v).max()),
            'max_abs_deg_time_ms':float(diff('torque')['t'][np.argmax(abs(delta))]),
            'residual_reduction_1s_pct':float(100*(1-result['torque']['flexion_at_1s_deg']/result['noII_torque']['flexion_at_1s_deg']))}
    result['max_abs_change_fine_ia_deg']=float(np.max(abs(np.rad2deg(diff('ia')['th']-diff('fine_ia')['th']))))
    result['pointwise_convergence_below_0.00003_deg']=result['max_abs_change_fine_ia_deg']<.00003
    print('Largest change with half step',result['max_abs_change_fine_ia_deg'])
    assert result['flex']['V_MN_ext_30ms']<0 and result['flex']['V_MN_flex_30ms']>0
    ratio=float(result['half_ia']['max_extension_deg']/result['ia']['max_extension_deg'])
    result['half_pulse']={'ratio':ratio,'previous_range':[.49,.51],'within_previous_range':abs(ratio-.5)<.01}
    print('Half-amplitude response',result['half_pulse'])
    assert result['torque']['Lfiber_ext_peak_50ms']>0 and result['torque']['II_ext_peak_50ms']>0
    assert result['torque']['flexion_at_1s_deg']<result['noII_torque']['flexion_at_1s_deg']<result['off_torque']['flexion_at_1s_deg']
    for case,col in [('ia','stim'),('ii','stimII'),('ib','stimIb'),('flex','stimFlex'),('torque','tap'),('noII_torque','tap'),('off_torque','tap'),('off_ia','stim'),('half_ia','stim'),('fine_ia','stim')]:
        signal=load(case)
        t=signal['t']
        amp=1 if col=='tap' or case=='half_ia' else 2
        width=25 if col=='tap' else 30
        # The variable-step integrator can record either limit of a step at its exact time.
        assert (signal[col][(t>0)&(t<width)]==amp).all() and (signal[col][(t<0)|(t>width)]==0).all()
        assert all((signal[k]==0).all() for k in ['stim','stimII','stimIb','stimFlex','tap'] if k!=col)
    for name in ['control','noII_control','off_control','fine_control']:
        signal=load(name)
        assert (abs(np.rad2deg(signal['th'])-45)<.001).all()
    assert abs(diff('noII_torque')['V_SN_II_ext']).max()<1e-5
    print(result['II_difference'])
    result['repeat']=repeat
    (W/'results.json').write_text(json.dumps(result,indent=2))
    assert set(repeat)=={'control','ia','torque'} and all(value['exact'] for value in repeat.values())
    if not (result['half_pulse']['within_previous_range'] and result['pointwise_convergence_below_0.00003_deg']):
        raise SystemExit('Outside earlier criteria. See half_pulse and pointwise_convergence in results.json.')
    print('All verification tests passed.')
 else: raise SystemExit('Incomplete trial set')
