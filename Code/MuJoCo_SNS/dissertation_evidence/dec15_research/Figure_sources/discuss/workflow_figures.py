"""Produce the Discussion diagrams on a 6.389 inch text column, using point coordinates."""
from pathlib import Path
import math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyBboxPatch
mpl.rcParams.update({'savefig.dpi':180,'font.family':'Arial','pdf.fonttype':42,'ps.fonttype':42,
                     'pdf.compression':6,'font.size':10.5})
d=Path(__file__).resolve().parent
out=d.parent/'src/figs/70-overall'
W=460
ink='#153447'
edge='#476378'
light='#f1f6f9'
teal='#095B60'
mint='#e6f4f1'
gold='#8a5d14'
cream='#fff6df'
base='#f4f4f4'
def start(h):
    global fig,ax
    fig=plt.figure(figsize=(W/72,h/72),dpi=144)
    ax=fig.add_axes([0,0,1,1])
    ax.set(xlim=(0,W),ylim=(h,0))
    ax.set_axis_off()
def end(name,alt):
    fig.savefig(out/(name+'.pdf'),metadata={'Title':name.replace('_',' ').capitalize(),'CreationDate':None,'ModDate':None})
    fig.savefig(d/(name+'.png'))
    (out/(name+'_alt.txt')).write_text(alt.strip()+'\n',encoding='utf-8')
    plt.close(fig)
def label(x,y,s,b=False,c=ink,fs=10.5,w=0):
    artist=ax.text(x,y,s,ha='center',va='center',color=c,weight='bold' if b else 'normal',
            fontsize=fs,linespacing=1.13,zorder=5)
    if w:
        ext=artist.get_window_extent(fig.canvas.get_renderer())
        if ext.width/fig.dpi*72>w-8:print('Width check',round(ext.width/fig.dpi*72,1),w,s)
def box(x,y,w,h,title,text='',fg=edge,bg=light,dashed=False):
    ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0,rounding_size=4',facecolor=bg,
       edgecolor=fg,linewidth=1.16,linestyle=(0,(3,2)) if dashed else 'solid',zorder=2))
    if text:
        n=text.count('\n')+1
        label(x,y-6.6*n-1,title,True,fg if fg!=edge else ink,10.8,w)
        label(x,y+7.1,text,False,ink,10.5,w)
    else:
        label(x,y,title,True,fg if fg!=edge else ink,10.8,w)
def arrow(*points,c=ink,ls='solid',size=6.2):
    (x0,y0),(x,y)=points[-2:]
    a=math.atan2(y-y0,x-x0)
    u,v=math.cos(a),math.sin(a)
    tx,ty=x-size*u,y-size*v
    xs,ys=zip(*points[:-1],(tx+u,ty+v))
    ax.plot(xs,ys,color=c,lw=1.25,solid_capstyle='butt',solid_joinstyle='round',ls=ls,zorder=3)
    ax.add_patch(Polygon([(x,y),(tx-.50*size*v,ty+.50*size*u),(tx+.50*size*v,ty-.50*size*u)],
                         facecolor=c,edgecolor='none',zorder=4))
start(247)
# Mechanical specifications feed the actuator choice. The actuator and controller branches meet at the closed-loop test.
box(66,30,128,55,'Human targets (Ch. 2)','Joint torque and\nrange of motion')
box(230,30,134,55,'Select actuators','Diameter, resting length,\nand number of BPAs')
box(390,30,136,55,'BPA model (Ch. 3)','Force at each pressure\nand length')
arrow((130,30),(162.5,30))
arrow((322,30),(297.5,30))
box(230,106,134,55,'Design routes (Ch. 4)','Predict torque over\nthe joint RoM')
arrow((230,58),(230,78))
box(390,106,136,55,'SNS selection (Ch. 5)','Select feedback pathways\nusing the SADb',teal,mint)
box(66,178,128,54,'Refine design','Change the route or\nresize the actuators')
arrow((66,150.5),(66,68),(182,68),(182,58))
verts=[(230,147),(296,178),(230,209),(164,178)]
ax.add_patch(Polygon(verts,fc='white',ec=ink,lw=1.2,zorder=2))
label(230,178,'Meets both\ntargets?',True)
arrow((230,134),(230,146.5))
arrow((163.5,178),(130.5,178))
label(147,169,'No')
box(390,178,136,54,'Closed-loop test (Ch. 6)','Simulate joint motion\nunder load',teal,mint)
arrow((296.5,178),(321.5,178))
label(309,169,'Yes')
arrow((390,134),(390,150.5),c=teal)
box(390,233,136,23,'Commit to hardware','',edge,base,True)
arrow((390,205.5),(390,221))
label(352,213,'If successful',False,teal)
end('design_workflow',"""Human joint torque and range of motion (Chapter 2) and the BPA force model (Chapter 3) guide actuator selection. The torque model in Chapter 4 tests the route. Revise the route or actuator choice if either target fails. A separate box on the right, SNS selection (Chapter 5), points down to the closed-loop test in Chapter 6. Test the controller with the selected mechanical design before committing to hardware.""")
start(226)
box(230,24,456,44,'Proposed trial application','Save the model, controller, and test conditions together. Repeat a trial with one change.',gold,cream,True)
x1,x2,x3=70,230,390
for x in [x1,x2,x3]:
    arrow((x,46.5),(x,62.5),c=gold,ls=(0,(2.5,1.3)),size=5.5)
box(x1,91,136,56,'Select a model','OpenSim, CAD, or\nAnimatLab files',edge,base)
box(x2,91,136,56,'Prepare mechanics','Joint axes, muscle paths,\ninertia, and contact')
box(x3,91,136,56,'Connect the SNS','Motor commands and\nsensory feedback')
arrow((138.5,91),(161.5,91))
arrow((298.5,91),(321.5,91))
arrow((390,119.5),(390,137.5))
box(x3,166,136,56,'Run the trial','MuJoCo or Simulink\nwith a specified stimulus')
box(x2,166,136,56,'Tune the controller','Vary conductances within\nbounds to fit a target')
box(x1,166,136,56,'Inspect and export','Neural activity, muscle\nforces, and joint motion')
arrow((321.5,158),(298.5,158))
arrow((298.5,175),(321.5,175))
arrow((161.5,166),(138.5,166))
arrow((390,194.5),(390,214),(70,214),(70,194.5))
label(230,206,'Compare trials without retuning')
end('proposed_trial_app',"""A dashed band represents a proposed application for saving and repeating complete neuromechanical trials. The existing tools prepare an OpenSim, CAD, or AnimatLab model, connect the neural controller, and run a trial. Researchers can alternate simulation with tuning or keep the settings fixed. They can compare and export neural activity, muscle forces, and joint motion.""")

