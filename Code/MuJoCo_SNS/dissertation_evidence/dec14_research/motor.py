from art import *
Names={'w2l':'W2L','w2lvar':'W2Lvar','s3k':'s3k','syn6':'syn6','biw2lvarplus_pelvic':'BiW2Lvar+','robot2372':'robot2372','aarl':'AARL biped model'}
series=['w2lvar','syn6','s3k']
conditions={k:'Gait2392, recorded inputs' for k in series}
conditions.update(w2l='Bilateral walker',aarl='Y7 placement trial',robot2372='Reduced pelvic lift',biw2lvarplus_pelvic='Gait2392, pelvic lift')
def data(m):return read(W/'netdata'/(m+'.csv'))
def reciprocal(c,a,b):
 for k,(i,j) in enumerate([(a,b),(b,a)]):
    side='r' if k==0 else 'l';off=.28+.44*k
    c.edge(i,j,(side,off),('l' if side=='r' else 'r',off))
def motor(m):
 bi=m.startswith('bi');li=m=='w2l';simple=m in ('robot2372','aarl','s3k')
 h=1020 if not simple else 885
 c=Circuit(Names[m].replace(' ','-')+'_B',Names[m]+'    /    PF inputs and motor feedback',conditions[m]+'   ·   Left knee   ·   Selected connections',h,data(m))
 muscles=['rect_fem','semimem'] if bi else ['vas_med','bifemsh']
 labels=['Rectus femoris','Semimembranosus'] if bi else ['Knee extensor','Knee flexor'] if li else ['Vastus medialis','Biceps femoris, short head']
 ym=352
 if simple:pf=[('PF_E2_l','E2',402),('PF_E1_l','E1',660),('PF_F1_l','F1',918)]
 elif m=='syn6':pf=[('PF_S'+i+'_l','S'+i,185+j*190) for j,i in enumerate('214356')]
 elif li:pf=[('L Knee PF ext','Knee / ankle ext.',420),('L Knee PF flx','Knee / ankle flx.',900)]
 elif bi:pf=[('PF_BI_JOINT_RECT_l','Rectus femoris',275),('PF_KNEE-F_l','Knee flx.',660),('PF_BI_JOINT_HAM_l','Hamstrings',1045)]
 else:pf=[('PF_KNEE-E_l','Knee ext.',333),('PF_KNEE-F_l','Knee flx.',660),('PF_HIP-E_l','Hip ext.',987)]
 for j,(k,label,x) in enumerate(pf):
    c.node(k,x,175,'PF '+label,'PF',324 if li else 304 if bi else 170 if m=='syn6' else 220)
 for i,mus in enumerate(muscles):
    a='E' if not i else 'F';o='F' if not i else 'E';r='r' if not i else 'l';l='l' if not i else 'r'
    x=lambda v:v if not i else width-v
    f=lambda v:v if not i else 1-v
    side='ext' if not i else 'flx'
    j='L Knee ';p=j+side+' ';mn='L Knee MN '+side if li else 'MN_'+mus+'_l'
    c.node(a+'M',x(445),ym,'Extensor MN' if not i else 'Flexor MN','MN',250,81,mn)
    c.node(a+'mu',x(148),ym,('Extensor' if not i else 'Flexor') if li else ('RF' if not i else 'SM') if bi else 'VM' if not i else 'BF short','MUSCLE',202,72)
    c.edge(a+'M',a+'mu',l,r,phys='motor command')
    chosen=[k for k,t,v in pf if (k,mn) in c.db]
    for ind,k in enumerate(chosen):
        both= k in ['PF_E1_l','PF_S1_l','PF_S4_l']
        attach=.82 if k=='PF_KNEE-F_l' else f(.32) if both else .5
        c.edge(k,a+'M',('b',attach),('t',.16+.68*ind/(len(chosen)-1) if len(chosen)>1 else .5))
    # The muscle-to-sensor stroke indicates the quantity entering the receptor.
    for idx,(sens,y) in enumerate([('Ia',510),('II',670),('Ib',817)] if not li else [('Ia',525),('Ib',690)]):
        sensor=p+('Ia IN' if sens=='Ia' else 'Ib') if li else sens+'_'+mus+'_l'
        c.node(a+sens,x(173),y,sens,'sense',106,60,sensor)
        c.edge(a+'mu',a+sens,(l,.5 if idx==0 else .5-idx*.082),l,[(x(34-idx*13),ym-idx*72*.082),(x(34-idx*13),y)],phys=dict(Ia='stretch signal',Ib='force',II='length')[sens])
    if li or bi:
        y=860 if li else 861
        c.node(a+'R',x(481),y,'Renshaw','RC',182,64,mn+' RE' if li else 'RC_'+mus+'_l')
        c.edge(a+'M',a+'R',(r,.68),r,[(x(618),ym+81*.18),(x(618),y)])
        c.edge(a+'R',a+'M',('t',f(.92)),('b',f(.95)),[(x(557.44),y-57),(x(596),y-57),(x(596),428),(x(557.5),428)])
    if not simple:
        c.node(a+'ia',x(439),525 if li else 510,'Ia IN','IN',166,58,p+'Ia' if li else 'IaIN_'+mus+'_l')
        c.edge(a+'Ia',a+'ia',r,l)
    if li:
        c.edge(a+'R',a+'ia','t','b',expected='inh')
        k=pf[i][0]
        c.edge(k,a+'ia',('b',f(.11)),('t',f(.18)),[(x(293.64),445),(x(385.88),445)])
        c.edge(a+'Ib',a+'M',r,('b',f(.092)),[(x(291),690),(x(291),481),(x(343),481)])
    elif simple:
        for idx,g in enumerate(['Ia','II','Ib']):
            px=344+idx*60;y0=[510,670,817][idx]
            c.edge(a+g,a+'M',(r,.32 if g=='Ia' else .5),('b',f((px-320)/250)),[(x(px),y0-10.8 if g=='Ia' else y0)])
        if i==0:
            c.node('ibext',539,821,'Ib IN','IN',115,60,'IBEXC_knee_ext_l')
            c.via('EIb','ibext',('b',.60),('b',.5),894)
            c.edge('ibext','EM','t',('b',.876))
    else:
        c.edge(a+'Ia',a+'M',('t',.5),('b',f(.12)),[(x(173),447),(x(350),447)])
        c.node(a+'IIx',x(352),618,'II exc. IN','IN',168,58,'IIX_'+mus+'_l')
        c.edge(a+'II',a+'IIx',(r,.28),l)
        c.edge(a+'IIx',a+'M',('t',f(.22)),('b',f(.25 if bi else .316)),[(x(304.96),571),(x(293),571),(x(293),424),(x(382.5 if bi else 399),424)])
        if bi:
            c.edge(a+'R',a+'ia',('t',f(.51)),('b',f(.94)),[(x(482.82),564),(x(512.04),564)],expected='inh')
        if not bi:
            c.node(a+'IIi',x(461),715,'II inh. IN','IN',176,58,'IIIN_'+mus+'_l')
            c.edge(a+'II',a+'IIi',(r,.73),l)
        c.node(a+'ibi',x(366),759 if bi else 837,'Ib inh. IN','IN',182,58,'IBIN_'+mus+'_l')
        c.edge(a+'Ib',a+'ibi',r,l)
        c.edge(a+'ibi',a+'M',('t',f(.96)),('b',f(.83)),[(x(449.72),681 if bi else 792),(x(566),681 if bi else 792),(x(566),452),(x(527.5),452)])
 if bi or m=='w2lvar':
    # The same knee flexor PF excites the Ia INs of both antagonists.
    # Leave room above the two Ia INs for the two descending inputs.
    for n in c.N.values():
        if n['y']>410:n['y']+=60
    for edge in c.E:
        for v in edge['pts']:
            if v['y']>410:v['y']+=60
    for i,a in enumerate('EF'):
        x=lambda p:p if not i else width-p
        f=lambda p:p if not i else 1-p
        k='PF_KNEE-F_l'
        pa=('b',f(.42 if bi else .26))
        pb=('t',f(.44))
        c.via(k,a+'ia',pa,pb,465 if bi else 436,expected='exc')
    c.notes.append('Knee flexor PF excites both Ia interneurons. Each synapse has a maximum conductance of 0.5 µS.')
 if not simple:
    reciprocal(c,'Eia','Fia')
    if bi or li:
        if ('RC_rect_fem_l','RC_semimem_l') in c.db or li:
            c.via('ER','FR',('b',.45),('b',.55),987 if bi else 927)
            c.via('FR','ER',('b',.8),('b',.2),1014 if bi else 954)
 for i,a in enumerate(['E','F']):
    o='F' if not i else 'E';x=lambda n:n if not i else width-n
    r='r' if not i else 'l'; l='l' if not i else 'r'
    if simple:
        c.edge(a+'Ia',o+'M',(r,.75),(l,.65),[(x(500),525),(x(705),ym+12.15)])
    else:
        c.edge(a+'ia',o+'M',('t',.65 if not i else .35),(l,.32),[(x(615),462),(x(710),ym-14.58)])
        if not (bi or li):
            dy=60 if m=='w2lvar' else 0
            c.edge(a+'IIi',o+'M',r,(l,.77),[(x(594),715+dy),(x(594),557+i*38+dy),(x(722),557+i*38+dy),(x(722),ym+21.87)])
 if m=='robot2372':
    c.node('vest',660,647,'Vestibular','port',188,62,'VEST_l')
    for i,a in enumerate(['EM','FM']):c.edge('vest',a,('t',.32 if not i else .68),('r' if not i else 'l',.26),[(626 if not i else 694,332.56)])
 if simple:c.h=1015
 if bi or li:c.h=1062
 if bi or m=='w2lvar':c.h+=60
 if bi:c.notes.append('RF is rectus femoris. SM is semimembranosus. These are the biarticular channels in the pelvic-lift trial.')
 else:c.notes.append(' and '.join(labels)+'.')
 if m in series:
    c.txt(660,c.h-57,'Ia, II, and Ib inputs came from a prescribed trajectory.',30)
    c.h+=77
 if m in series:c.notes.append('The training trial prescribed the sensory input histories. Muscle paths indicate the corresponding physical quantities.')
 if m=='aarl':
    c.txt(660,954,'The Y7 torque controller compensated the synaptic current at each MN.',30)
    c.h=1080
 if m=='aarl':c.notes.append('Y7 compensated synaptic drive at the motor neurons when imposing its torque commands.')
 if li:c.notes.append('The extensor and flexor PF neurons each excite the corresponding Ia interneuron through a 0.5 µS synapse.')
 for edge in c.E:
    if c.N[edge['fromId']]['role']=='PF' and c.N[edge['toId']]['type']=='IN-IaIN':
        edge['view']={'stroke':'#006ba5'}
 c.export()
if __name__=='__main__':
 for m in Names:motor(m)
