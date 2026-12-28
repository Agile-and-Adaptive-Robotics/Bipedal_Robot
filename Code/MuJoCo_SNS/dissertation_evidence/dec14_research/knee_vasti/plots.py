"""Produce vector plots from the measured knee signals, using matching controls."""
from summarize import W, diff
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.labelcolor':'#123044','xtick.color':'#123044','ytick.color':'#123044','axes.edgecolor':'#617783','xtick.major.width':.65,'ytick.major.width':.65,'text.color':'#123044','axes.titlecolor':'#123044','axes.titleweight':'bold','axes.titlesize':11})
blue='#00679c'
red='#b23e22'
shade='#ede8d5'
orange='#c86810'
purple='#844a85'
def line(ax,t,y,is_ext=True,show=True):
    l=ax.plot(t,y,color=blue if is_ext else red,ls='-' if is_ext else (0,(4,2)),lw=1.35)[0]
    if show:
        j=np.argmax(np.abs(y))
        ax.plot(t[j],y[j],color=l.get_color(),marker='o' if is_ext else 's',ms=3.5,markeredgewidth=.65,mec='white',zorder=5)
def base(ax,w,tmax):
    ax.axvspan(0,w,fc=shade,lw=0,zorder=-3)
    ax.axhline(0,color='#7d8f96',lw=.65,zorder=-2)
    ax.grid(axis='y',color='#d4dddf',lw=.5,zorder=-4)
    ax.set_axisbelow(True)
    ax.set_xlim(-10,tmax)
    ax.set_xticks(np.linspace(0,tmax,3))
    ax.tick_params(axis='both',pad=2,length=2.7)
def dump(name):
    fig.savefig(W/(name+'.pdf'))
    fig.savefig(W/(name+'.png'),dpi=150)
    plt.close(fig)
def panel(ax,letter,title,gutter):
    # Figure coordinates keep letters aligned across rows with different tick widths.
    bounds=ax.get_position()
    heading=ax.set_title(title,loc='left',pad=7)
    ax.annotate(f'({letter})',xy=(bounds.x0-gutter,bounds.y1),xycoords=fig.transFigure,
                xytext=(0,7),textcoords='offset points',ha='left',va='baseline',
                fontsize=heading.get_fontsize(),fontweight='bold')
fig,axes=plt.subplots(4,3,figsize=(7.2,5.95),sharey='row')
fig.subplots_adjust(left=.162,right=.97,top=.935,bottom=.167,wspace=.30,hspace=.43)
fig.align_ylabels(axes[:,0])
fig.legend(handles=[Line2D([0],[0],color=blue,marker='o',lw=1.4,ms=4,label='Vasti'),Line2D([0],[0],color=red,marker='s',ls=(0,(4,2)),lw=1.4,ms=4,label='BFSH'),Patch(fc=shade,label='2 nA pulse, 30 ms')],ncol=3,loc='lower center',bbox_to_anchor=(.5,.004),frameon=False,columnspacing=1.35,handletextpad=.5)
for i,(tag,title) in enumerate(zip(['ia','ii','ib'],['Ia input','II input','Ib input'])):
    d=diff(tag)
    panel(axes[0,i],'ABC'[i],title,.152 if i==0 else .049)
    for j,(key,units,label,tmax) in enumerate([('V_MN',1,'MN voltage\n(mV)',120),('A',100,'Activation\n(% points)',120),('F',1,'Total force\n(N)',160),('th',-180/np.pi,'Extension\n(degrees)',400)]):
        a=axes[j,i]; t=d['t']; k=(t>=-10)&(t<=tmax)
        base(a,30,tmax)
        if j==3:
            a.plot(t[k],d[key][k]*units,lw=1.35,color='#183848')
        else:
            line(a,t[k],d[key+'_ext'][k]*units)
            line(a,t[k],d[key+'_flex'][k]*units,False)
        if i==0:a.set_ylabel(label,labelpad=4)
        a.margins(y=.15)
fig.text(.566,.091,'Time from stimulus onset (ms)',ha='center')
dump('knee_reflex_responses')
fig,axes=plt.subplots(2,2,figsize=(7.2,4.4))
fig.subplots_adjust(left=.155,right=.961,top=.908,bottom=.15,wspace=.67,hspace=.67)
fig.align_ylabels()
d=diff('torque');c=diff('noII_torque');o=diff('off_torque')
for ax,letter,label,ys,ylabel,tmax in [
  (axes[0,0],'A','Mean vastus fiber', [((d['Lfiber_ext']*1e3),'Fiber length')], 'Length (mm)',150),
  (axes[0,1],'B','Mean currents', [(d['Ia_ext'],'Ia'),(d['II_ext'],'II')], 'Current (nA)',150),
  (axes[1,0],'C','Initial response',[(np.rad2deg(d['th']),'All pathways'),(np.rad2deg(o['th']),'No synapses')],'Flexion (°)',200),
  (axes[1,1],'D','Recovery',[(np.rad2deg(d['th']),'All pathways'),(np.rad2deg(c['th']),'Fixed II input')],'Flexion (°)',2000)]:
    t=d['t']; k=(t>=-10)&(t<=tmax)
    base(ax,25,tmax)
    for i,(y,n) in enumerate(ys):
        ax.plot(t[k],y[k],lw=1.45 if i==0 else 1.2,color=blue if i==0 else red,ls='-' if i==0 else (0,(4,2)),label=n,marker='o' if i==0 else 's',markevery=[np.searchsorted(t[k],round(tmax*(.5 if i==0 else .7)))],ms=4,mec='white',mew=.6)
    panel(ax,letter,label,.145)
    if len(ys)>1:ax.legend(fontsize=10,loc='upper right',ncol=1,frameon=True,framealpha=1,edgecolor='none',facecolor='white',borderpad=.2,handlelength=1.75,handletextpad=.35)
    ax.set_ylabel(ylabel);ax.margins(y=.12)
fig.text(.558,.025,'Time from flexion moment onset (ms)',ha='center')
dump('knee_mechanical_stretch')
