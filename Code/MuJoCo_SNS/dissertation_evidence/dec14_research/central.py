from motor import *
def central(m):
 li=m=='w2l';sy=m=='syn6';bi=m.startswith('bi');bot=m in ['robot2372','aarl']; simple=bot or m=='s3k'
 c=Circuit(Names[m].replace(' ','-')+'_A',Names[m]+'    /    Rhythm and pattern formation',conditions[m]+'   ·   Left side unless marked right   ·   Selected pathways',1130,data(m))
 N=c.node;E=c.edge
 def skip(a,b,f,z):
    x,y=c.pos(a,('b',f));u,v=c.pos(b,('t',f))
    E(a,b,('b',f),('t',f),[(x,y+42),(z,y+42),(z,v-44),(u,v-44)])
 def pair_block(k,y,leg,real,inn,label):
    for i,p in enumerate('EF'):
        x=[380,940][i];lbl=label[i]
        N(k+p,x,y,lbl,leg,224,74,real[i])
        N(k+'i'+p,660,y+(-54 if not i else 54),['Ext. IN','Flx. IN'][i],'IN',168,60,inn[i])
    for i,p in enumerate('EF'):
        a,b=('r','l') if not i else ('l','r')
        f=.23+i*.54
        E(k+p,k+'i'+p,(a,f),b)
        E(k+'i'+p,k+'FE'[i],a,(b,f))
 def row(k1,k2,k3,txt1,txt2,txt3,y,role1='RG',role3='RG'):
    a=str(y)+'a';b=str(y)+'b';d=str(y)+'c'
    N(a,164,y,txt1,role1,292,60,k1);N(b,640,y,txt2,'IN',360,60,k2);N(d,1130,y,txt3,role3,338,60,k3)
    E(a,b,'r','l');E(b,d,'r','l')
 def cross(y):
    c.txt(10,y,'Connections to the opposite side',31,'bold','left')
    if m in ('w2lvar','syn6'):
        row('RG_E_l','V3E_l','RG_E_r','RG ext.','V3E','Right RG ext.',y+70)
        row('RG_F_l','V0D_l','RG_F_r','RG flx.','V0D','Right RG flx.',y+148)
        c.h=y+278
    else:
        row('RG_F_l','CIN_F_l','RG_F_r','RG flx.','Commissural IN','Right RG flx.',y+70);c.h=y+198
 if li:
    for j,(rk,lab) in enumerate([('RG','RG'),('Hip PF','Hip PF'),('Knee PF','Knee PF')]):
        y=245+j*281
        for i,v in enumerate(['ext','flx']):
            r='L '+rk+' '+v
            N(r,[531,789][i],y,lab+' '+v+'.','RG' if j==0 else 'PF',224,68)
            N(r+' IN',[299,1021][i],y,v.capitalize()+'. IN','IN',142,88)
            E(r,r+' IN','l' if not i else 'r','r' if not i else 'l')
            if j:
                k='L RG '+v;f=(.36 if j==1 else .9);f=1-f if i else f
                if j==1:E(k,r,('b',f),('t',f))
                else:skip(k,r,.74 if not i else .26,[647,673][i])
        a='L '+rk+' ext';b='L '+rk+' flx'
        c.via(a+' IN',b,'b',('b',.76),y+96)
        c.via(b+' IN',a,'t',('t',.25),y-96)
        for t,(r,lab2) in enumerate([('L Hip flx Ia IN','Hip flx. Ia'),('L Hip flx II','Hip flx. II'),('L Ank ext Ib','Ankle Ib')]):
            ky=r+str(j);N(ky,88,y+(t-1)*74,lab2,'sense',166,58,r)
            E(ky,a+' IN','r',('l',.17+t*.33))
        k='HipE'+str(j);N(k,1210,y,'Hip ext. II','sense',178,65,'L Hip ext II');E(k,b+' IN','l','r')
    c.txt(10,972,'Contact and commissural pathways',31,'bold','left')
    row('L heel contact','L heel Ib IN','L RG ext','Heel contact','Heel and Ib IN','RG ext.',1045,'sense')
    row('L RG ext','L ext CIN','R RG ext IN','RG ext.','Extensor CIN','Right RG ext. IN',1124,'RG','IN')
    row('L RG flx','L flx CIN','R RG flx','RG flx.','Flexor CIN','Right RG flx.',1203)
    c.h=1430
    for i,(r,t,l) in enumerate([('L Ank ext Ib','Ankle Ib','sense'),('L heel Ib IN','Heel and Ib IN','IN'),('R RG flx','Right RG flx.','RG')]):
        N(r,[164,640,1130][i],1282,t,l,[292,360,338][i])
        if i:E(prev,r,'r','l')
        prev=r
    c.notes+=['Repeated afferents represent the same signals. Ankle Ib is the plantarflexor input. Knee PF also drives the ankle. CIN is a commissural interneuron. The heel and Ib interneuron also excites the same-side extensor PF neurons and motor neurons and inhibits the opposite flexor RG. Toe contact excites only the same-side ankle extensor motor neuron.']
 else:
    pair_block('r',239,'RG',['RG_E_l','RG_F_l'],['InE_l','InF_l'],['RG ext.','RG flx.'])
    def sensors(k,y):
        for i,lst in enumerate([[('Ia_vas_med_l','VM Ia'),('II_vas_med_l','VM II'),('Ib_vas_med_l','VM Ib')],[('Ia_psoas_l','Psoas Ia'),('II_psoas_l','Psoas II')]]):
            a=k+'EF'[i];x=103 if not i else 1217
            hits=[(r,t) for r,t in lst if (r,c.N[a]['source_id']) in c.db]
            if len(hits)==3:c.N[a]['view']['height']=82
            for n,(r,t) in enumerate(hits):
                z=n-(len(hits)-1)/2
                q=k+r;N(q,x,y+76*z,t,'sense',183,57,r);E(q,a,'l' if i else 'r',('r' if i else 'l',.5+z*.30))
    if bot:
        N('HEEL_l',108,198,'Heel','sense',181);N('TOE_l',108,290,'Toe','sense',181)
        E('HEEL_l','rE','r',('l',.28));E('TOE_l','rE','r',('l',.72))
        c.via('HEEL_l','rF','t',('t',.52),132)
    else:sensors('r',239)
    if sy:
        for i,g in enumerate([2,3,6,5,1,4]):
            a='PF_S'+str(g)+'_l';N(a,112+i*182,481,'PF S'+str(g),'PF',147,70)
            for p in 'EF':
                if ('RG_'+p+'_l',a) in c.db:E('r'+p,a,('b',(.09+i*.27) if p=='E' else (.15+(i-3)*.35)),('t',.5 if g!=5 else .26 if p=='E' else .74))
        N('PF_IN_E_l',664,640,'Ext. IN','IN',184)
        N('PF_IN_F_l',914,740,'Flx. IN','IN',184)
        for i,g in enumerate([2,3,6,1,4]):
            a='PF_S'+str(g)+'_l';ex=i<3
            E(a,'PF_IN_'+('E' if ex else 'F')+'_l',('b',.28),('t',.18+.32*i if ex else .25+(i-3)*.5))
            q='PF_IN_'+('F' if ex else 'E')+'_l'
            E(q,a,('l' if ex else 'r',.2+(i if ex else i-3)*.29),('b',.72),[(c.pos(a,('b',.72))[0],(722+i*18 if ex else 622+(i-3)*30))])
        c.txt(10,833,'Sensory inputs to the pattern formation layer',31,'bold','left')
        for i,g in enumerate([1,2,4]):
            N('s'+str(g),320+i*340,1050,'PF S'+str(g),'PF',155,65,'PF_S'+str(g)+'_l')
        for i,(r,t) in enumerate([('Ia_vas_med_l','VM Ia'),('II_vas_med_l','VM II'),('Ib_vas_med_l','VM Ib')]):
            q='pf'+r;N(q,320+i*340,909,t,'sense',186)
            c.N[q]['source_id']=r
            for j,g in enumerate([1,2,4]):
                if (r,'PF_S'+str(g)+'_l') in c.db:
                    E(q,'s'+str(g),('b',.23+.27*j),('t',.19+i*.31))
        cross(1174)
    else:
        if simple:
            for i,p in enumerate('EF'):
                for j in [1,2]:
                    a='PF_'+p+str(j)+'_l';k=str(j)+p
                    N(k,[380,940][i],310+j*209,'PF '+p+str(j),'PF',220,69,a)
                    if j==1:E('r'+p,k,('b',.5),('t',.5))
                    else:skip('r'+p,k,.79 if not i else .21,[525,795][i])
                N('i'+p,660,514+i*215,['Ext. IN','Flx. IN'][i],'IN',170,68,'PF_IN_'+p+'_l')
            for i,p in enumerate('EF'):
                for j in [1,2]:
                    r='r' if not i else 'l';l='l' if not i else 'r'
                    E(str(j)+p,'i'+p,(r,.25),(l,.24 if j==1 else .76))
                    E('i'+p,str(j)+'FE'[i],(r,.24 if j==1 else .76),(l,.75))
            if not bot:
                sensors('1',519);sensors('2',728)
            else:
                c.txt(660,824,'Contact acts on the RG. The PF neurons receive no direct sensory input.',30)
            if m=='robot2372':
                c.txt(10,898,'Extensor load feedback',31,'bold','left')
                for i,(r,t) in enumerate([('Ib_vas_med_l','VM Ib'),('IBEXC_knee_ext_l','Knee Ib IN'),('LBIN_l','Load IN'),('RG_E_l','RG ext.')]):
                    N(r,150+338*i,978,t,['sense','IN','IN','RG'][i],240)
                    if i:E(prev,r,'r','l')
                    prev=r
                cross(1074)
            else:cross(908)
        else:
            for i,joint in enumerate(['HIP','KNEE']):
                k=str(i);y=514+i*268
                pair_block(k,y,'PF',['PF_'+joint+'-'+p+'_l' for p in 'EF'],['PF_IN_'+joint+'-'+p+'_l' for p in 'EF'],[joint.title()+' PF '+p+'.' for p in ['ext','flx']])
                for j,p in enumerate('EF'):
                    if not i:E('r'+p,k+p,('b',.48),('t',.48))
                    else:skip('r'+p,k+p,.8 if not j else .20,[525,795][j])
                sensors(k,y)
            if bi:
                for i,p in enumerate('EF'):
                    a=['PF_BI_JOINT_RECT_l','PF_BI_JOINT_HAM_l'][i];N(a,[380,940][i],1010,['Rectus femoris PF','Hamstrings PF'][i],'PF',329,70)
                    E('1'+p,a,'b','t')
                    x=[188,1132][1-i];c.edge('0'+'FE'[i],a,('b',.78 if not i else .22),('t',.86 if not i else .14),[(1003 if not i else 317,612),(765 if not i else 555,612),(765 if not i else 555,919 if not i else 876),(498 if not i else 822,919 if not i else 876)])
                c.h=1180
            else:cross(968)
    c.notes.append('VM denotes vastus medialis. A repeated sensory label denotes the same neuron. The drawing selects positive maximum conductances, which can be modulated during a trial.')
 c.export()
if __name__=='__main__':
 for m in Names:central(m)
