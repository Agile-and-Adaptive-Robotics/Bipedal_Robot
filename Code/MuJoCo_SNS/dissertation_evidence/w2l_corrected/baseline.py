from run import *
from variant import export
from contact import contact
import hashlib
before=here.parent/'variant'
prior=before/'runs'
def config(k):return json.loads((prior/(k+'.json')).read_text())['settings']
def baseline():
 for f in ['w2l_li.xml','w2l_li_muscles.json','run.py','timing.py','base.py','air_filtered.xml','ground.xml']:
  assert (here/f).read_bytes()==(before/f).read_bytes()
 rec=config('zero_bias')
 export(circuit(rec['tau'],**rec['gains']))
 def links(dir):
  return {(r['source'],r['destination']):r for r in csv.DictReader((dir/'synapses.csv').open())}
 a,b=links(before),links(here)
 assert len(a)==len(b)==208 and len(a.keys()-b.keys())==2
 assert all(a[k]==b[k] for k in a.keys()&b.keys())
 assert (here/'cells.csv').read_bytes()==(before/'cells.csv').read_bytes()
 for s,o in [('L','R'),('R','L')]:
  assert a[s+' ext CIN',o+' RG ext']['sign']=='inh' and b[s+' ext CIN',o+' RG ext IN']['sign']=='exc'
  assert b[s+' RG ext IN',s+' RG flx']['sign']=='inh'
 check('Only two projections changed. Extensor commissural cells now excite opposite extensor interneurons. 100 neurons, 206/208 synapses and mechanical source identical. Matched pulses at saved times. Stage 3 uses no SNS and is reused.')
 for k in ['tune_3','stage2','s2_off','stage2_R','s2_off_R','full','zero_bias','stage5']:
  cfg=config(k);cfg['tag']='same_'+k
  ans=run(**cfg)
  assert ans['settings']==cfg
  if cfg['stage']>=4 and ans['reason']=='completed':contact(cfg['tag'])
 check('Matched comparisons finished before optimizer.')
if __name__=='__main__':baseline()
