from pathlib import Path
import csv,collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon,Circle
from math import sin,cos,atan2
w=Path(__file__).resolve().parent
out=w/'src/figs/97-AppendixF'
details=[]
for n in (410,606):
    pop={p['population']:p['role'] for p in csv.DictReader((w/f'{n}_populations.csv').open())}
    raw=list(csv.DictReader((w/f'{n}_synapses.csv').open()))
    conn={(r['source'],r['target']):r for r in raw}
    assert len(pop)==n and len(conn)=={410:1364,606:6864}[n]
    assert all(r==conn[r['source'],r['target']] for r in raw)
    assert sum(p in ['rhythm','pattern'] for p in pop.values())==12
    assert sum(pop[a] in ['rhythm','pattern'] for a,b in conn)==(372 if n==410 else 466)
    assert sum(pop[a]=='pattern' and pop[b]=='MN' for a,b in conn)==340
    def check(a,b,sign='+',cross=False):
        r=conn[a+suffix if a!='DRIVE' else a,b+(opp if cross else suffix)]
        assert r['sign']==sign and float(r['max_uS'])>0
        details.append({'circuit':n,**r})
    for suffix,opp in [('_r','_l'),('_l','_r')]:
        assert sum(t=='MN' and p.endswith(suffix) for p,t in pop.items())==46
        for phase,other in [('E','F'),('F','E')]:
            check('DRIVE','RG_'+phase)
            check('RG_'+phase,'In'+phase)
            check('In'+phase,'RG_'+other,'-')
            for j in '12':
                pf='PF_'+phase+j
                check('RG_'+phase,pf)
                check(pf,'PF_IN_'+phase)
                check('PF_IN_'+phase,'PF_'+other+j,'-')
                for a,b in conn:
                    if a==pf+suffix and pop[b]=='MN':
                        assert b.endswith(suffix)
                        check(pf,b[:-2])
        check('RG_F','CIN_F')
        check('CIN_F','RG_F','-',True)
        if n==606:
            for inputs,phase in [(['Ia_psoas','II_psoas'],'F'),(['Ib_soleus','II_soleus','HEEL','TOE'],'E')]:
                for inp in inputs:
                    for target in ['RG_'+phase,'PF_'+phase+'1','PF_'+phase+'2']:check(inp,target)
            check('HEEL','RG_F','-')
            check('MN_soleus','RC_soleus')
            check('RC_soleus','MN_soleus','-')
            check('Ia_tib_ant','IaIN_tib_ant')
            check('IaIN_tib_ant','MN_soleus','-')
    print(n,len(conn),len(raw))
with (w/'shown.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(details[0]))
    wr.writeheader();wr.writerows(details)
W,H=446,282
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42})
fig=plt.figure(figsize=(W/72,H/72))
ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,W);ax.set_ylim(H,0);ax.axis('off')
ink='#153142';line='#70858e';blue='#00689c';red='#ac381f'
RG='#e2f1fb';PF='#e1f4ed';MN='#faebce';gray='#f2f4f6'
texts=[]
def text(x,y,s,ha='center',wt='normal',sz=10):
    return ax.text(x,y,s,va='center',ha=ha,color=ink,weight=wt,fontsize=sz,zorder=5,linespacing=1.15)
def box(x,b,y,s,color=gray,h=19):
    ax.add_patch(Rectangle((x,y-h/2),b-x,h,facecolor=color,edgecolor=line,lw=.7))
    texts.append((text((x+b)/2,y,s),b-x,h))
def route(x,y,u,v,kind='+'):
    c=blue if kind=='+' else red
    t=atan2(v-y,u-x)
    def pt(i,j):return u-i*cos(t)-j*sin(t),v-i*sin(t)+j*cos(t)
    a,b=pt(6 if kind=='+' else 3.1,0)
    ax.plot([x,a],[y,b],color=c,linewidth=1.05,solid_capstyle='butt')
    if kind=='+':ax.add_patch(Polygon([pt(.6,0),pt(6.3,-3),pt(6.3,3)],closed=True,edgecolor=c,facecolor='white',lw=1.05))
    else:ax.add_patch(Circle(pt(2.9,0),2.8,ec='none',fc=c))
def row(y,s1,s2,s3,x=130,v=149,u=286,z=305):
    box(1,x,y,s1);box(v,u,y,s2);box(z,445,y,s3)
    route(x,y,v,y);route(u,y,z,y,'-')
text(1,8,'A    Pathways in both controllers','left','bold',11)
route(260,8,280,8);text(284,8,'Excitatory','left')
route(359,8,379,8,'-');text(383,8,'Inhibitory','left')
box(1,59,66,'Drive',gray,85)
box(341,445,66,'46 motor\nneurons\nper side',MN,85)
for y,p,nam in [(33,'E','Extensor'),(99,'F','Flexor')]:
    box(80,176,y,nam+' RG',RG)
    box(211,310,y,'PF '+p+'1 and '+p+'2',PF)
    for l,r in [(59,80),(176,211),(310,341)]:route(l,y,r,y)
for x in [128,260.5]:
    for dx,p,d in [(-22,'E',1),(22,'F',-1)]:
        m=x+dx
        box(m-19,m+19,66,p+' IN',gray,17)
        route(m,66-d*23.5,m,66-d*8.5)
        route(m,66+d*8.5,m,66+d*23.5,'-')
row(128,'Flexor RG','Commissural IN','Opposite flexor RG')
ax.plot([1,445],[146,146],color='#abbfc9',linewidth=.7)
text(1,159,'B    Feedback during the Gait2392 trial','left','bold',11)
for y,l,r in [(180,'Psoas Ia and II','Flexor RG and PF F1, F2'),(204,'Soleus Ib and II','Extensor RG and PF E1, E2')]:
    box(1,130,y,l);box(152,309,y,r,PF)
    route(130,y,152,y)
box(331,445,180,'Foot load',gray)
box(331,445,204,'Heel and toe inputs',gray)
route(331,204,309,204)
ax.plot([388,388],[189.5,194.5],lw=1.05,color=ink)
row(237,'Tibialis anterior Ia','Ia inhibitory IN','Soleus MN')
row(265,'Soleus MN','Renshaw cell','Soleus MN')
fig.canvas.draw()
for t,x,y in texts:
    bb=t.get_window_extent()
    assert bb.width*72/fig.dpi<x-3 and bb.height*72/fig.dpi<y,(t.get_text(),bb,x,y)
fig.savefig(out/'spike_circuits.pdf')
fig.savefig(w/'spike_circuits.png',dpi=180)
(out/'spike_circuits_alt.txt').write_text('A. Each side has an extensor and a flexor rhythm generator half-center. Each excites two pattern formation channels. The two groups inhibit each other through interneurons in each layer. The four channels converge on motor neurons with different weights. Each flexor half-center inhibits the other side through a commissural interneuron. B. In the Gait2392 ground trial, psoas Ia and II excite flexor channels. Soleus Ib and II and two inputs derived from the same foot load excite extensor channels. The tibialis anterior Ia pathway inhibits the soleus motor neuron through an interneuron. That motor neuron also activates its own Renshaw cell, which inhibits it in turn.\n',encoding='utf8')
