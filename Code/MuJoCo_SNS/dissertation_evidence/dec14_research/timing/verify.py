from pathlib import Path
import csv,hashlib,json,re
D=Path(__file__).parent; C=Path('D:/Users/Ben Bolen/NeuroCampaign_20261102_9h')
P=Path('D:/Users/Ben Bolen/NeuroCampaign_20261031/physics')
J=Path('D:/temp/codex_merge_dec10/joint_limit_benchmark.json')
O=Path('D:/temp/dec14_appendix_review/src/chapters/60-sns.tex').read_text('utf8')
A=(D.parents[1]/'src/chapters/60-sns.tex').read_text('utf8')
with (D/'timing.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['operation','unit','reference','modified','change_pct','source_ref','source_mod','sha256_ref','sha256_mod'])
 def pair(label,unit,files,get,check=True):
    h=[hashlib.sha256(p.read_bytes()).hexdigest() for p in files]
    ref,mod=[get(json.loads(p.read_text('utf8')),i) for i,p in enumerate(files)]
    delta=100*(mod/ref-1.)
    w.writerow([label,unit,ref,mod,delta,*files,*h])
    print(label,'%.3f %.3f %+.1f%%'%(ref,mod,delta))
    if check:
        for pattern in [f'{ref:.3f} {unit}',f'{mod:.3f} {unit}',f'{delta:+.1f}'+r'\%']:
            assert pattern in A,pattern
 ids=['source_native_s1','source_baseline_s1']
 pair('BiW2Lvar+ Stage 1 full','s',[C/'timings'/k/'RESULT.json' for k in ids],lambda t,i:t['total_process_wall_s'])
 pair('BiW2Lvar+ Stage 1 neural','s',[C/'configurations'/(k+'.result.json') for k in ids],lambda t,i:t['compiled']['neural_step_wall_s'])
 pair('Thelen replay','s',[P/f'source_dynamic_full_{k}_8s/SUMMARY.json' for k in ['rigid','compliant']],lambda t,i:t['cases'][0]['warmed_wall_s'])
 pair('syn6 standing','s',[P/'SOURCE_DYNAMIC_CHECKPOINT.json']*2,lambda t,i:t['standing'][['rigid','compliant'][i]]['protocol_wall_s'])
 pair('Hinge stop','ms',[J]*2,lambda t,i:t['median_ms_per_one_second_trial'][['constant','depth_dependent'][i]])
 for n in (1,2):
    pair('Passive joint run '+str(n),'ms',[D/f'run{n}/result.json']*2,lambda t,i:t['timing_q25_median_q75_ms'][['linear','nonlinear'][i]][1],n==1)
for file in ['linear.csv','nonlinear.csv']:
 assert (D/'run1'/file).read_bytes()==(D/'run2'/file).read_bytes()
print('Two angle, velocity, and torque records identical across processes.')
for name in ['sns_capability','sns_model_configurations','sns_curriculum','sns_runtime']:
 def quantity(t):
    s=t.split(r'\label{tab:'+name+'}')[1].split(r'\bottomrule')[0].split(r'\toprule')[1]
    return len(re.findall(r"[\w.]+",re.sub(r'\\[a-zA-Z]+\{[^}]+\}|\\[a-zA-Z]+','',s)))
 print(name,quantity(O),quantity(A))
