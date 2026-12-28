"""Replay one retained setting in its own folder. Defaults and results remain untouched."""
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import json, sys
import numpy as np
import run, plane
kept=tuple(k.stem for k in run.runs.glob('*.json') if not k.stem.startswith('verify_'))
if len(sys.argv)!=2 or sys.argv[1] not in kept:raise SystemExit('Choose one trial: '+', '.join(kept))
name=sys.argv[1]
prior=run.runs
record=json.loads((prior/(name+'.json')).read_text())
params=record['settings']
assert params['tag']==name
engine=plane if record.get('planar') else run
from tempfile import mkdtemp
dest=run.here/'repeat'
dest.mkdir(exist_ok=True)
engine.runs=Path(mkdtemp(dir=dest,prefix=name+'_'))
summary=engine.run(**params)
print('Replay saved in',engine.runs)
with np.load(prior/(name+'.npz')) as a,np.load(engine.runs/(name+'.npz')) as b:
    assert sorted(a.files)==sorted(b.files)
    failed=[k for k in a if k not in b or not np.array_equal(a[k],b[k])]
print('Different arrays:',failed)
run.check(f'Replay {name}, arrays with differences {failed}')
assert not failed

