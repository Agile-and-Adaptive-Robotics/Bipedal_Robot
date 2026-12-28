"""Secondary scoring check, no physics or parameter search."""
from pathlib import Path
import csv, json, numpy as np
from scipy.ndimage import median_filter
R=Path(__file__).parent
records=[]
for tag in ['full','zero_bias']:
 p=R/'runs'/tag
 W=json.loads(p.with_suffix('.json').read_text())['W']
 z=np.load(R/(tag+'_geometry.npz'))['clearance']*1000
 a=np.load(p.with_suffix('.npz'));dt=float(a['dt'])
 assert abs(dt-.002)<1e-7
 load=a['load'].reshape((-1,2,2)).sum(-1)/W
 assert z.shape==load.shape and z.max()<100
 st=median_filter((load>.05).astype('int8'),size=(51,1))
 ev=json.loads((R/('contact_'+tag+'.json')).read_text())
 for j,side in enumerate('LR'):
  steps=np.rint(np.array(ev[side]['touch'])/dt).astype(int)
  assert np.all(steps==np.flatnonzero(np.diff(st[1000:,j])>0)+1001)
  for lo,hi in zip(steps,steps[1:]):
   # Require the same swing foot above floor, low load, and opposite foot bearing weight.
   ok=(z[lo:hi,j]>1)&(load[lo:hi,j]<.025)&(load[lo:hi,1-j]>.05)
   times=np.where(np.diff(np.r_[False,ok,False].astype(np.int8))!=0)[0].reshape(-1,2)
   for dur in [40,80,120]:
    pk=max([float(z[lo+a0:lo+b0,j].max()) for a0,b0 in times if (b0-a0-1)*dt>=dur/1000]+[0.0])
    for threshold in [5,10,20,25,30,35,40]:
     records.append(dict(trial=tag,side=side,from_s=lo*dt,to_s=hi*dt,duration_ms=dur,cutoff_mm=threshold,peak_mm=pk,qualifies=int(pk>=threshold)))
with (R/'clearance_sensitivity.csv').open('w',newline='')as out:
 w=csv.DictWriter(out,fieldnames=records[0]);w.writeheader();w.writerows(records)
for tag in ['full','zero_bias']:
 for dur in [40,80,120]:
  print(tag,dur,[(th,[sum(r['qualifies'] for r in records if (r['trial'],r['side'],r['duration_ms'],r['cutoff_mm'])==(tag,s,dur,th)) for s in 'LR']) for th in [5,10,20,25,30,35,40]])

