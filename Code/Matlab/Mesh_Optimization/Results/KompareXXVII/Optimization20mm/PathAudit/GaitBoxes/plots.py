"""Plot saved signed torque arrays with file-specific motion extrema."""
from audit import D,BASE,Z,labels,motions,np,rows,write,json,record
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib import patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap as CM, Normalize
from matplotlib.ticker import MaxNLocator
import sys
ink='#163343';muted='#405866'
mpl.rcParams.update({'font.family':'Arial','font.size':11,'axes.spines.top':False,'axes.spines.right':False,
  'axes.labelcolor':ink,'axes.titlecolor':ink,'text.color':ink,'axes.edgecolor':'#90A4AC','axes.titleweight':'bold',
  'xtick.color':muted,'ytick.color':muted,'figure.facecolor':'white','pdf.fonttype':42,'axes.unicode_minus':True})
axis={'knee_angle_r':'Knee angle','ankle_angle_r':'Ankle angle','hip_flexion_r':'Hip flexion','hip_adduction_r':'Hip adduction','lumbar_bending':'Lumbar bending','lumbar_extension':'Lumbar extension','subtalar_angle_r':'Subtalar angle','mtp_angle_r':'MTP angle'}
cols=['#121C26','#993366','#004488','#BB4400','#006644']
styles=['-','--',(0,(4,1.6,1.2,1.6)),(0,(1.5,1.1)),(0,(7,2.3))]
marks=['o','s','^','D','v']
lab=['Normal','Crouch 1','Crouch 2','Crouch 3','Crouch 4']
road=[pe.Stroke(linewidth=3.45,foreground='white',alpha=.95),pe.Normal()]
def legend(fig,y):
    fig.legend(handles=[Line2D([],[],color=c,ls=s,marker=m,lw=2,ms=5.2,label=l) for c,s,m,l in zip(cols,styles,marks,lab)],loc='center',bbox_to_anchor=(.5,y),frameon=False,handlelength=3.0,ncol=5,columnspacing=2.7,fontsize=11)
def scale(data,force=False):
    lo=min(0,np.nanmin(data));hi=max(0,np.nanmax(data))
    if lo<0<hi or force:
        hi=max(-lo,hi);lo=-hi;colors=['#395993','#a2c6e1','#fcfaf0','#f3c078','#b54e23']
    else:
        colors=['#faf8e8','#9ed5cc','#429998','#185875']
        if lo<0:colors.reverse()
    return CM.from_list('torque',colors),Normalize(lo,hi)
def bounds(v):
    return v.min(),v.max()
def coords(key,v):
    if key not in motions['normal'].dtype.names:return bounds(v)
    return min(v.min(),min(d[key].min() for d in motions.values())),max(v.max(),max(d[key].max() for d in motions.values()))
def midpoint(v):
    return np.r_[v[0],(v[:-1]+v[1:])/2,v[-1]]
def plot(ax,x,y,p,s,v,scale_info,title,missing=False,markers=True):
    cm,norm=scale_info
    ax.set_facecolor('#edf0f2');ax.set_title(title,loc='left',fontsize=13,pad=11)
    im=ax.pcolormesh(midpoint(x),midpoint(y),np.ma.masked_invalid(v),cmap=cm,norm=norm,shading='flat',rasterized=True)
    ax.add_patch(Rectangle((x.min(),y.min()),np.ptp(x),np.ptp(y),lw=.9,ec='#66777e',fc='none'))
    u,w=coords(p,x);l,h=coords(s,y);dx=w-u;dy=h-l
    ax.set(xlim=(u-.025*dx,w+.025*dx),ylim=(l-.025*dy,h+.025*dy),xlabel=axis[p]+' (°)',ylabel=axis[s]+' (°)')
    if len(x)==5:
        xx,yy=np.meshgrid(x,y);good=np.isfinite(v)
        ax.scatter(xx[good],yy[good],s=9,color='#1e3742',edgecolors='white',lw=.4,zorder=2)
        ax.set_xticks(x);ax.set_yticks(y)
        for key,vs,ends in [(p,x,(u,w)),(s,y,(l,h))]:
            extra=[val for val in ends if min(abs(vs-val))>np.ptp(vs)*.15]
            if extra:(ax.set_xticks if key==p else ax.set_yticks)(np.sort(np.r_[vs,extra]))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.tick_params(labelsize=10,pad=3)
    for i in reversed(range(5)):
        d=motions[labels[i]]; c=cols[i];style=styles[i]
        k=dict(color=c,ls=style,lw=1.75 if i else 2.1,zorder=10-i,path_effects=road)
        if not missing:
            X,Y=d[p],d[s];x0,x1=bounds(X);y0,y1=bounds(Y)
            ax.plot([x0,x1,x1,x0,x0],[y0,y0,y1,y1,y0],**k)
            if markers:ax.plot(x0,y1,marker=marks[i],color=c,mec='white',mew=.65,ms=5.1,zorder=12)
        else:
            # Show only the two known bounds. No line implies a missing joint excursion.
            if p in d.dtype.names:
                for a in bounds(d[p]):ax.plot([a,a],[l,h],**k)
            else:
                for a in bounds(d[s]):ax.plot([u,w],[a,a],**k)
    return im
def fighead(text,sub,height,which):
    fig=plt.figure(figsize=(15.4,height))
    fig.text(.041,1-.52/height,text,size=20,weight='bold')
    fig.text(.041,1-.91/height,sub,fontsize=11.5,color=muted)
    fig.text(.958,1-.49/height,which,ha='right',fontsize=11.5,weight='bold',color='#276969')
    legend(fig,1-1.28/height)
    return fig
def cbar(fig,im,x,y,height,title):
    bar=fig.colorbar(im,cax=fig.add_axes([x,y,.011,height]))
    bar.locator=MaxNLocator(nbins=5);bar.update_ticks()
    bar.ax.tick_params(labelsize=10);bar.outline.set_visible(False)
    bar.set_label(title,labelpad=6,fontsize=10.5)
def lower(fig,p,s,y,missing=False):
    fig.text(.041,y,'File extrema (°)',size=11,weight='bold')
    fig.text(.041,y-.04,axis[p],size=10.5,color=muted)
    fig.text(.041,y-.08,axis[s],size=10.5,color=muted)
    for j,n in enumerate(labels):
        x=.248+.151*j
        fig.text(x,y,lab[j],color=cols[j],weight='bold',size=10.8,ha='center')
        for v,key in enumerate([p,s]):
            val='unreported'
            if key in motions[n].dtype.names:val=' to '.join(f'{a:.2f}'.replace('-','−') for a in bounds(motions[n][key]))
            fig.text(x,y-.04*(v+1),val,ha='center',size=10.5)
def csvfile(p):return np.genfromtxt(p,names=True,delimiter=',')
def mesh(d,a,b,key):
    x,y=np.unique(d[a]),np.unique(d[b]);v=np.full((len(y),len(x)),np.nan)
    assert len(v.ravel())==len(d)
    v[y.searchsorted(d[b]),x.searchsorted(d[a])]=d[key]
    return x,y,v
def finish(fig,pdf,name,alt,save=True):
    pdf.savefig(fig,dpi=140)
    if save:fig.savefig(D/(name+'.png'),dpi=117)
    (D/(name+'_alt.txt')).write_text(alt+'\n',encoding='utf8')
    plt.close(fig)
def triple(pdf,name,title,sub,x,y,p,s,vals,ttl,foot,tag):
    missing=any(key not in motions['normal'].dtype.names for key in [p,s])
    fig=fighead(title,sub,8.15,tag)
    sc=scale(vals)
    for i,(v,t) in enumerate(zip(vals,ttl)):
        ax=fig.add_axes([.064+.295*i,.335,.246,.397])
        im=plot(ax,x,y,p,s,v,sc,t,missing)
        if i:ax.set_ylabel('');ax.tick_params(labelleft=False)
    cbar(fig,im,.92,.34,.39,'Torque (N·m)')
    lower(fig,p,s,.206,missing)
    desc=('Line pairs show the ankle limits only. The motion files omit '+('MTP' if 'mtp_angle_r' in (p,s) else 'subtalar')+' angles.' if missing else 'Each box spans one file’s minimum and maximum on both axes.')
    fig.text(.041,.070,desc+'  Dots mark sampled angles. Gray indicates untested, excluded, or infeasible values.',size=10.6)
    fig.text(.041,.031,foot,size=10.6,color=muted)
    finish(fig,pdf,name,title+'. '+sub+' '+desc+' '+foot)
def archive(pdf):
    data=rows(D/'torque_surfaces.csv')
    for r in rows(D/'targets.csv'):
        n=int(r['id']);p=r['primary'];s=r['secondary']
        points=[i for i in data if int(i['id'])==n]
        x,y=[np.unique([float(t[k]) for t in points]) for k in ('p_deg','s_deg')]
        def surface(k):
            return np.array([float(t[k]) if int(t['graded']) else np.nan for t in points]).reshape(5,5).T
        values=[surface(k) for k in ('target_Nm','baseline_Nm','comparison_Nm')]
        for k,v in zip(('baseline_usable','comparison_usable'),values[1:]):v[surface(k)==0]=np.nan
        foot='The human target uses maximum isometric force times signed moment arm. Colors show the nearest sampled value.'
        if not int(r['robot_secondary_moves']):foot='The robot held the secondary joint fixed. The human reference sampled both coordinates.' 
        if n in (13,14):foot='Both BPA surfaces here use the archived ankle origin. The separate heel comparison restores the calcaneus offset.'
        if n==8:foot='The baseline has two undefined values at 110° hip flexion. Both appear in gray.'
        if n>=24 and n!=27:foot='The graded hip domain excludes 10 combinations. Gray cells also mark angles outside the test range.'
        if n==1:foot='Historical 40 mm comparison only. Use the separate four-BPA and six-BPA figures for the current 20 mm designs.'
        trial='Redesign' if 'redesign' in r['design'] else 'Survey design'
        sub='Right side    /    '+axis[p]+' torque    /    OpenSim target    '+r['OpenSim_targets'].replace('+',' + ')
        triple(pdf,f"{n:02d}_"+r['site'],r['muscle'],sub,x,y,p,s,values,['OpenSim target','Baseline BPA route',trial+f"   ·   {r['count']} × {r['diameter_mm']} mm"],foot,f'SURVEY     {n:02d} / 27')
def heels(pdf):
    d=rows(D/'torque_surfaces.csv')
    for n in (13,14):
        v=[i for i in d if int(i['id'])==n]
        x=np.unique([float(t['p_deg']) for t in v]);y=np.unique([float(t['s_deg']) for t in v])
        h,b=[np.array([float(t[k]) for t in v]).reshape(5,5).T for k in ('target_Nm','comparison_Nm')]
        if n==13:
            z=np.array(json.loads((D.parent/'heel_check.json').read_text())[1]['torque'])
            m='Medial';count=12
        else:
            raw=csvfile(D/'lateral_heel.csv')
            np.testing.assert_allclose(mesh(raw,'ankle_deg','knee_deg','archived_Nm')[2],b)
            z=mesh(raw,'ankle_deg','knee_deg','heel_Nm')[2];m='Lateral';count=3
        def met(v):return np.sum(v*np.sign(h)>=abs(h)-1e-6)
        triple(pdf,'heel_'+m.lower(),m+' gastrocnemius','Ankle torque    /    '+str(count)+' × 20 mm BPAs    /    Same hardware and guide points in both calculations',x,y,'ankle_angle_r','knee_angle_r',[h,b,z],
               ['OpenSim target',f'Ankle origin   ·   {met(b)}/25 met',f'Heel origin   ·   {met(z)}/25 met'],
               'Negative torque produces plantarflexion. The heel test restores the translation at neutral subtalar angle. The two designs use different physical endpoints.','HEEL CHECK')
def paired(pdf,title,sub,src,axes,keys,names,foot,name):
    fig=fighead(title,sub,11.15,'TWO-AXIS CHECK')
    p,s=names;d=csvfile(src)
    for j,(coord,(a,b)) in enumerate(zip((p,s),keys)):
        x,y,h=mesh(d,*axes,a);_,_,t=mesh(d,*axes,b)
        v=t*np.sign(h)-abs(h)
        assert np.isfinite([h,t]).all()
        sc=scale([h,t]);z=.572-.363*j
        for i,(surface,caption) in enumerate(zip([h,t,v],['OpenSim','BPA','Surplus'])):
            ax=fig.add_axes([[.06,.357,.69][i],z,.222,.259])
            ttl=axis[coord].replace(' angle','')+'   /   '+caption if i<2 else 'Signed torque surplus'
            im=plot(ax,x,y,p,s,surface,sc if i<2 else scale([v],True),ttl)
            if i:ax.set_ylabel('');ax.tick_params(labelleft=False)
            if i>0:cbar(fig,im,.589 if i==1 else .922,z,.259,'N·m')
            if i==2 and np.min(v)<0<np.max(v):
                ax.contour(x,y,v,levels=[0],colors=['#3e4246'],linewidths=.8)
    fig.text(.041,.121,'Each box spans the extrema of one OpenSim motion. Gray lies outside the test grid. The first two panels in each row share a torque scale.',size=10.8)
    fig.text(.041,.083,'Surplus = BPA torque in the target direction − target magnitude. Positive values meet the target. The dark contour marks zero where the sign changes.',size=10.8)
    fig.text(.041,.043,foot,size=10.8,color=muted)
    finish(fig,pdf,name,title+'. '+sub+' Two rows compare the target, BPA torque, and signed surplus. '+foot)
def detail(pdf):
    lumbar=('lumbar_extension','lumbar_bending')
    paired(pdf,'Erector spinae   /   four BPAs','Right side    /    Axial rotation fixed at 0°    /    4,331 sampled postures    /    2,624 met both targets',D.parent/'lumbar_2d.csv',('E','B'),[('human_E','robot_E'),('human_B','robot_B')],lumbar,'The four BPAs were active at 3,493 postures. At 838 postures the model assigns zero available torque. Box locations omit the gait’s axial rotation.','lumbar_four')
    paired(pdf,'Erector spinae   /   six BPAs on two rails','Right side    /    Axial rotation fixed at 0°    /    4,331 of 4,331 postures met both targets in the loaded calculation',Z/'lumbar_angles.csv',('extension_deg','bending_deg'),[('human_extension_Nm','rail_extension_Nm'),('human_bending_Nm','rail_bending_Nm')],lumbar,'The modeled installation requires 58–65 mm of initial length take-up. That installation remains unresolved. The four-BPA case uses different geometry.','lumbar_six')
    paired(pdf,'Semimembranosus and semitendinosus','Right side    /    12 × 20 mm BPAs    /    2:1 travel    /    169 of 169 postures met both targets',Z/'semi_G2.csv',('hip_deg','knee_deg'),[('hip_target_Nm','robot_hip_Nm'),('knee_target_Nm','robot_knee_Nm')],('hip_flexion_r','knee_angle_r'),'This AARL design uses the summed active torques of both muscles. The original 27-route survey uses semimembranosus alone.','hamstrings')
    paired(pdf,'Medial gastrocnemius   /   AARL heel route','Right side    /    11 × 20 mm BPAs    /    3:1 travel    /    169 of 169 postures met both targets',Z/'calf_G3.csv',('knee_deg','ankle_deg'),[('knee_target_Nm','robot_knee_Nm'),('ankle_target_Nm','robot_ankle_Nm')],('knee_angle_r','ankle_angle_r'),'The sagittal ankle model includes the heel offset. Crouch 1 and 4 exceed the tested +20° ankle limit. The calf packing study left four BPAs unplaced.','medial_aarl')
if __name__=='__main__':
    mode=sys.argv[1]
    with PdfPages(D/(mode+'.pdf')) as pdf:
        if mode=='detail':detail(pdf);heels(pdf)
        elif mode=='survey':archive(pdf)
        else:raise ValueError(mode)
    record('Exported '+mode+'.pdf, individual plots, and text alternatives.')

