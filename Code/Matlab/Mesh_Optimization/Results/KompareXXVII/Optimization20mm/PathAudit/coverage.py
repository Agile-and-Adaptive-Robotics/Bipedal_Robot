"""Calculate angle-area coverage from the saved MATLAB grid."""
from paths import HERE, save, log
import numpy as np
t=np.genfromtxt(HERE/'lumbar_2d.csv',delimiter=',',names=True)
assert t.size==4331
w=np.where(np.isin(t['E'],[-20,15]),.5,1)*np.where(abs(t['B'])==15,.5,1)
def pct(mask):return 100*np.average(mask,weights=w)
rows=[]
active=t['active']==1
for n in range(1,13):
    def met(q):
        h=t['human_'+q]
        return active & (t['robot_'+q]*(n/4)*np.sign(h)>=abs(h)-1.e-6)
    e,b=met('E'),met('B')
    if n==4:
        assert np.array_equal(e,t['met_E']) and np.array_equal(b,t['met_B'])
        assert np.all((e&b)[t['B']==0])
    rows.append(dict(count=n,active_pct=pct(active),extension_pct=pct(e),
                     bending_pct=pct(b),both_pct=pct(e&b),active_poses=sum(active),
                     extension_hits=sum(e),bending_hits=sum(b),both_hits=sum(e&b),poses=t.size))
save('lumbar_counts.csv',rows)
log('Saved PathAudit/lumbar_counts.csv from independent parallel load copies. The original four-copy results match the MATLAB flags.')

