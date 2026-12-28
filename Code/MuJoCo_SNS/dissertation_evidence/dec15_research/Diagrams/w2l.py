"""Reposition the saved left knee pathways without changing a single parameter."""
from art import *
src = Path.home()/'Dissertation_Handoff/Advisor_Scoring/Dec14_Review/Chapter6_Final/Research/Connectomes/W2L/W2L_B.sns.json'
d=json.loads(src.read_text(encoding='utf8')); N={n['id']:n for n in d['nodes']}
E={(e['fromId'],e['toId']):e for e in d['edges']};done=set()
d['presentation']['paper']['height']=995
for i,c in enumerate("EF"):
    o="FE"[i]; pf="L Knee PF "+("flx" if i else "ext")
    x=lambda a:1320-a if i else a
    def node(k,a,b,w,h):
        n=N[k];n.update(x=x(a),y=b);n['view'].update(width=w,height=h)
    def port(k):
        s,off=(k,.5) if isinstance(k,str) else k
        if i:
            if s in 'lr':s='lr'[s=='l']
            else:off=1-off
        return dict(side=dict(l='left',r='right',t='top',b='bottom')[s],offset=off)
    def link(a,b,pa,pb,*pts):
        e=E[a,b];e.update(fromPort=port(pa),toPort=port(pb),pts=[dict(x=x(a),y=b) for a,b in pts]);done.add((a,b))
    a,b,m,r,ia,mu = [c+t for t in ['Ia','Ib','M','R','ia','mu']]
    node(pf,380,177,350,66)
    node(a,141,332,110,68)
    node(ia,451,332,190,68)
    node(r,451,527,190,68)
    node(b,141,688,110,68)
    node(m,380,688,276,88)
    node(mu,380,825,245,84)
    link(pf,m,('b',.24),('t',47/276))
    link(pf,ia,('b',246/350),'t')
    link(a,ia,'r','l')
    link(b,m,'r','l')
    link(r,ia,('t',.32),('b',.32))
    link(ia,o+'ia',('r',.25+.5*i),('l',.25+.5*i))
    link(r,o+'R',('r',.25+.5*i),('l',.25+.5*i))
    link(ia,o+'M',('b',.80),'l',(508,391),(592,391),(728,477),(728,688))
    link(m,r,('t',(481-242)/276),('b',125/190))
    link(r,m,('b',49/190),('t',(405-242)/276))
    link(m,mu,'b','t')
    link(mu,a,'l','l',(35,825),(35,332))
    link(mu,b,('l',.4),'b',(141,816.6))
assert set(E)==done
path=W/'W2L_B.sns.json'
write(path,d)
project.validate(d)
subprocess.run(['node',str(W/'editor.cjs'),str(path)],check=True)
render(path)
