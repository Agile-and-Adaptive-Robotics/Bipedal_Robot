from summarize import W, load, diff
import numpy as np
import json, csv
import scipy.io
def angle(dt):
    if dt==.25:
        a=load("ia","quarter");b=load('control','quarter')
        assert np.array_equal(a['t'],b['t'])
        for name in ('control','ia'):
            assert scipy.io.loadmat(W/'quarter'/(name+'.mat'),squeeze_me=True,variable_names=['maxStep'])['maxStep']==.00025
        return a['t'],np.rad2deg(b['th']-a['th'])
    d=diff('ia' if dt==1 else 'fine_ia')
    return d['t'],-np.rad2deg(d['th'])
records=[];prev=None
for dt in (1,.5,.25):
    t,v=angle(dt); assert np.isfinite(v).all()
    roi=(t>=0)&(t<=1000)
    m=int(np.argmax(v[roi]))
    row=[dt,max(v[roi]),t[roi][m]]
    if prev is not None:
        j=np.argmax(np.abs(v-prev))
        row += [abs(max(v[roi])-max(prev[roi])),abs(v[j]-prev[j]),t[j],abs(v[j]-prev[j])<.00003]
    else: row += ['']*4
    records.append(row);prev=v
    print(row)
with (W/'convergence.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['max_step_ms','peak_extension_deg','time_to_peak_ms','peak_change_from_previous_deg','max_abs_trace_change_deg','time_of_max_change_ms','under_previous_0.00003_deg']);wr.writerows(records)
