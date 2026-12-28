from art import *
def draw():
 rows=read(W/'knee/synapses.csv')
 c=Circuit('Knee_reflexes','Knee reflex pathways','Vastus medialis extends the knee. The short head of biceps femoris flexes it.',1305,rows,1)
 for idx,(rec,capt,signal) in enumerate([('Ia','Ia excitation and reciprocal inhibition','Length and velocity'),('II','Group II excitation and reciprocal inhibition','Fiber length'),('Ib','Ib inhibition of the active muscle','Muscle force')]):
    h=[151,500,895][idx];y=h+77;ym=y+(199 if idx==1 else 157)
    c.txt(10,h,'('+chr(65+idx)+')   '+capt,33,'bold','left')
    c.txt(1310,h,signal,30,'reg','right')
    for l in [True,False]:
        x=lambda v:v if l else 1320-v
        p='ext' if l else 'flex';o='flex' if l else 'ext';s=lambda n:n+'_'+p
        a='r' if l else 'l';b='l' if l else 'r'
        mn=rec+s('MN');mu=rec+s('muscle')
        c.node(s('SN_'+rec),x(230),y,rec,'sense',128)
        c.node(mn,x(335),ym,'Extensor MN' if l else 'Flexor MN','MN',222,64,s('MN'))
        c.node(mu,x(98),ym,'VM' if l else 'BF short','MUSCLE',150,68)
        c.edge(mn,mu,b,a,phys='excitation')
        c.edge(mu,s('SN_'+rec),'t',b,[(x(98),y)],phys=signal.lower())
        if rec!='II':
            c.node(s(rec+'IN'),x(485),y,rec+' IN','IN',175)
            c.edge(s('SN_'+rec),s(rec+'IN'),a,b)
            if rec=='Ia': c.edge(s('SN_Ia'),mn,'b',('t',.09 if l else .91))
        else:
            c.node(s('II_E'),x(335),y+99,'II exc. IN','IN',178,55)
            c.node(s('II_I'),x(494),y,'II inh. IN','IN',182)
            c.edge(s('SN_II'),s('II_I'),a,b)
            c.edge(s('SN_II'),s('II_E'),('b',.81 if l else .19),('t',.13 if l else .87))
            c.edge(s('II_E'),mn,'b','t')
    for l in [True,False]:
        x=lambda v:v if l else 1320-v
        p='ext' if l else 'flex';o='flex' if l else 'ext';s=lambda n:n+'_'+p
        a='r' if l else 'l';b='l' if l else 'r'
        if rec!='II':c.edge(s(rec+'IN'),rec+'IN_'+o,(a,.28 if l else .72),(b,.28 if l else .72))
        if rec=='Ib': c.edge(s('IbIN'),rec+s('MN'),'b',a,[(x(485),ym)])
        else: c.edge(s('IaIN' if rec=='Ia' else 'II_I'),rec+'MN_'+o,'b',b,[(x(485 if rec=='Ia' else 494),y+63),(x(794),ym)])
 assert len(c.E)==34 and len(rows)==22
 assert set(pair(e['source_record']) for e in c.E if 'source_record' in e)==set(c.db)
 c.notes=['Panels show the same antagonists and motor neurons. All three pathways are active in the combined circuit. VM is vastus medialis and BF short is the short head of biceps femoris.']
 c.export()
if __name__=='__main__':draw()

