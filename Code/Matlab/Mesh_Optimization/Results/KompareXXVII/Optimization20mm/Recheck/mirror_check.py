"""Necessary neutral-pose test against a hypothetical symmetric second set of BPAs."""
from seed_bays import *
knee_pose(m,d,'r',0.)
right=d.body('thigh_r');left=d.body('thigh_l')
normal=right.xmat.reshape(3,3).T@d.body('pelvis').xmat.reshape(3,3)[:,2]
mid=right.xmat.reshape(3,3).T@(left.xpos-right.xpos)/2
B=np.load(D/'repaired.npz');keys=['cam','semi','calf']
C=np.concatenate([B[k][0] for k in keys]);names=[k+str(i+1) for k in keys for i in range(B[k].shape[1])]
signed=(C-mid)@normal
image=C-2*signed[...,None]*normal
n=len(C);distance=distances(np.repeat(C.reshape(n,6),n,axis=0),np.tile(image.reshape(n,6),(n,1))).reshape(n,n)*1000-38
rows=[dict(line=k,gap_to_midplane_mm=signed[i].min()*1000-19,nearest_opposite=names[distance[i].argmin()],gap_to_mirror_mm=distance[i].min(),pairs_below_3mm=int(sum(distance[i]<3))) for i,k in enumerate(names)]
write('mirror_screen.csv',rows)
summary=dict(midplane_from_right_hip_mm=mid.tolist(),normal=normal.tolist(),enter_midplane=[r['line'] for r in rows if r['gap_to_midplane_mm']<0],
          too_close=[r['line'] for r in rows if r['gap_to_mirror_mm']<3],pairs_below_three=int((distance<3).sum()),pairs_overlapping=int((distance<0).sum()))
summary['midplane_from_right_hip_mm']=(1000*mid).tolist()
print(summary)
(D/'mirror_screen.json').write_text(json.dumps(summary,indent=2))
with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- Neutral symmetric installation check. {len(summary['enter_midplane'])} right BPAs cross the median plane, {summary['pairs_overlapping']} right-left pairs overlap.\n")
