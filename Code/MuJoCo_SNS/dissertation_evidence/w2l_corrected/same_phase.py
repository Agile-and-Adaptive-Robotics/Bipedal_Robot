from retime import *
if __name__=='__main__':
    for k,b in [('same_phase_R','stage2'),('same_phase_off_R','s2_off')]:
        p=pulse('same_'+b)
        check(f'Phase-controlled comparison {k}, {p}')
        run(k,config(b)['stage'],**dict(settings(b),pert=p))
