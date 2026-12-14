"""Additional comparisons using the existing BPA designs and recorded angles."""
from plots import *
def comparison():
    d=csvfile(D/'adductor_check.csv')[:-1];x,y,robot=mesh(d,'adduction_deg','flexion_deg','BPA_Nm')
    valid=mesh(d,'adduction_deg','flexion_deg','graded')[2]>0
    def margin(key):
        target=mesh(d,'adduction_deg','flexion_deg',key)[2]
        return np.where(valid,robot*np.sign(target)-abs(target),np.nan)
    v=[margin(k) for k in ('mag3_only_Nm','all_magnus_Nm','with_longus_brevis_Nm')]
    assert [np.sum(a>=-1e-6) for a in v]==[14,15,12]
    with PdfPages(D/'adductor_margin.pdf') as pdf:
        triple(pdf,'adductor_margin','Adductor magnus   /   how the target changes the result',
               'Signed hip adduction torque surplus    /    Same 12 × 20 mm BPAs in every panel    /    Fixed maximum isometric force for each OpenSim muscle',
               x,y,'hip_adduction_r','hip_flexion_r',v,
               ['Magnus 3 alone   ·   14/15','Magnus 1–3   ·   15/15','Plus longus and brevis   ·   12/15'],
               'The center panel uses the saved target. Positive surplus meets the target. The left panel includes one sign reversal. The right panel has three deficits.',
               'TARGET CHECK')
    boxes=[]
    for p,s,pair in [('lumbar_extension','lumbar_bending','Lumbar'),('hip_flexion_r','knee_angle_r','Hamstrings'),('knee_angle_r','ankle_angle_r','Medial gastrocnemius')]:
        lims={'hip_flexion_r':(-15,110),'knee_angle_r':(-120,0),'ankle_angle_r':(-50,20),'lumbar_extension':(-20,15),'lumbar_bending':(-15,15)}
        for label,d in motions.items():
            def outside(k):return (d[k]<lims[k][0])|(d[k]>lims[k][1])
            boxes.append(dict(route=pair,file=label+'.mot',samples=len(d),outside=int((outside(p)|outside(s)).sum()),
                              axis1=p,low1=lims[p][0],high1=lims[p][1],outside1=int(outside(p).sum()),
                              axis2=s,low2=lims[s][0],high2=lims[s][1],outside2=int(outside(s).sum())))
    write('range_check.csv',boxes)
    record('Saved the target sensitivity figure and sample counts beyond the higher-resolution torque grids. No gait torque interpolation was used.')
if __name__=='__main__':comparison()
