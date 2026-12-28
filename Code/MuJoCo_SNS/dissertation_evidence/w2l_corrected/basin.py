"""A 1% change on one parameter at a time for the 100-neuron setting with only sagittal freedom."""
from long import *
import copy
basecfg=setting('thresh_3_08')
def changed():
    for k in ['tau','te','tf','ct']:
        yield (k,)
    for k in ['gains','scales','normalize']:
        for sub in (range(3) if k=='scales' else basecfg[k]):yield (k,sub)
def test():
    items=[];idx=[]
    for p in changed():
        for F in [.99,1.01]:
            c=copy.deepcopy(basecfg)
            a=c
            for k in p[:-1]:a=a[k]
            a[p[-1]]*=F
            tag=f'basin_{len(items):03d}'
            idx.append(dict(parameter='.'.join(map(str,p)),factor=F))
            items.append((tag,'plane',c))
    check('Basin test: '+str(len(items))+' one-at-a-time 1% variations of all explicit conductances, adaptation, drives, sensor scales, contact conversion and normalization factors. Twelve seconds per trial.')
    with ProcessPoolExecutor(9)as pool:
        data=batch(pool,items)
    for z,u in zip(data,idx):
        z.update(u)
        z['passed']=z['reason']=='completed' and z['low_speed']>.05 and z['bad']==0 and min(z['L'],z['R'])>=6 and z['perr']<=.1 and z['air']<.05
    with (here/'basin.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print('Passed',sum(z['passed'] for z in data),'of',len(data),[(z['parameter'],z['factor'],z['t']) for z in data if not z['passed']])
if __name__=='__main__':test()
