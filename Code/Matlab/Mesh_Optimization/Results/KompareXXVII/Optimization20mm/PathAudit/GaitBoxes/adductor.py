"""Resolve route seed vs target by reproducing the actual archived hip surface."""
from audit import D,MODEL,osim,rows,np,write,setpose,record
def run():
    m=osim.Model(str(MODEL));s=m.initSystem()
    names=['add_mag1_r','add_mag2_r','add_mag3_r','add_long_r','add_brev_r']
    ms=[m.getMuscles().get(n) for n in names]
    ref=[r for r in rows(D/'torque_surfaces.csv') if r['site']=='add_mag_r']
    data=[]
    for r in ref+[None]:
        a,b=(float(r['p_deg']),float(r['s_deg'])) if r else (0.,0.)
        setpose(m,s,['hip_adduction_r','hip_flexion_r','hip_rotation_r'],[a,b,0])
        axis=m.getCoordinateSet().get('hip_adduction_r')
        moments=np.array([v.getMaxIsometricForce()*v.computeMomentArm(s,axis) for v in ms])
        actual=moments[:3].sum()
        saved=float(r['target_Nm']) if r else np.nan
        robot=float(r['comparison_Nm']) if r else np.nan
        data.append(dict(adduction_deg=a,flexion_deg=b,graded=int(r['graded']) if r else 0,
                         mag3_only_Nm=moments[2],all_magnus_Nm=actual,with_longus_brevis_Nm=moments.sum(),
                         saved_Nm=saved,error_Nm=actual-saved,BPA_Nm=robot))
    err=max(abs(r['error_Nm']) for r in data[:-1]);print('peak error',err,'home',data[-1])
    assert err<1e-6
    write('adductor_check.csv',data)
    for k in ['mag3_only_Nm','all_magnus_Nm','with_longus_brevis_Nm']:
        margin=[r['BPA_Nm']*np.sign(r[k])-abs(r[k]) for r in data if r['graded']]
        print(k,sum(t>=-1e-6 for t in margin),min(margin))
    record(f'OpenSim maximum-isometric comparison of the three magnus compartments reproduced all 25 values to within {err:.2g} N m. The 15 graded locations retain the survey mask.')
if __name__=='__main__':run()
