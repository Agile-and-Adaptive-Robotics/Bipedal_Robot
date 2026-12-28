from fine import *
def setting(name):
 return {k:v for k,v in read(name).items() if k!='tag'}
if __name__=='__main__':
 candidates=['motor_06_08','motor_06_18','motor_06_22','thresh_6_10','thresh_3_08']
 check('30 second tests, compliant lateral guide vs planar joints for five candidates. Reject failure, poor progression and double landings. Rank survivors by gait period and loading, separately check original MN definition.')
 items=[]
 for name in candidates:
    for mode in ['plane','free']:
        items.append(('long_'+mode+'_'+name,mode,dict(setting(name),dur=30.)))
 with ProcessPoolExecutor(9) as pool:res=batch(pool,items)
 (here/'long.json').write_text(json.dumps(res,indent=2))
