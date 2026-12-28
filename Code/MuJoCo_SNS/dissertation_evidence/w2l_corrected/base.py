from pathlib import Path
import sys, os, time, json, math, csv, re
import numpy as np
here=Path(__file__).resolve().parent
sp=Path("D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal")
li=sp/'w2l_li'
sys.path[:0]=[str(here),str(sp/'w2l_cpg'),str(li),str(sp)]
os.environ.setdefault("CONDA_PREFIX",sys.prefix)
import mujoco
import build_w2l_net as BW
from animatlab_muscle import AnimatlabMuscles
DT=.002
assert mujoco.__version__=='2.3.7' and BW.DT==DT
def check(s):
    with (here/'CHECKPOINT.md').open("a",encoding="utf8") as f: print("-",time.strftime("%H:%M:%S"),s,file=f)
def circuit(tau=.25,**params):
    BW.NAP['tau_max_h']=tau

    from variant import variant,DEFAULT
    custom={k:params.pop(k) for k in DEFAULT if k in params}
    assert set(params)<=set(BW.W2L_GAINS)
    net=BW.build(template_key='bilateralrg2',ib_ports=True,gains=params)
    assert (len(net.idx),net.n_synapses)==(96,204)
    return variant(net,BW,custom)
def drive(net,te=3,tf=4):
    u=net.make_inputs()
    for s in 'LR':
        for z,val in [('ext',te),('flx',tf)]:u[net.input_index(f'TONIC {s} RG {z}')]=val
    return u,[net.input_index("Stimulus_1"), net.input_index("Stimulus_2 (10nA)")]

