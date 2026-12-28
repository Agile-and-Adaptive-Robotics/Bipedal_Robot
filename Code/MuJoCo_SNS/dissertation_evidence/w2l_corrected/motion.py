"""Render stored poses only. The planar body geometry and recorded time steps are unaltered."""
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
from functools import lru_cache
import numpy as np
import mujoco, itertools, json
from scipy.spatial import ConvexHull
import xml.etree.ElementTree as ET
D=Path(__file__).parent
W,H=980,620
K=2
model=mujoco.MjModel.from_xml_path(str(D/'plane.xml'))
data=mujoco.MjData(model)
assert model.nq==11 and abs(model.opt.timestep-.002)<1e-12
def trial(tag):return dict(np.load(D/'runs'/(tag+'.npz')))
trials=[trial('plane5'),trial('long_plane_thresh_3_08')]
corners=np.array(list(itertools.product([-1.,1.],repeat=3)))
geomnames=['Root']+[k+'_'+s for s in 'LR' for k in ['femur','tibia','foot','toe']]+[k+'_'+s+'_contact' for s in 'LR' for k in ['foot','toe']]
G=[model.geom(n).id for n in geomnames]
paths=[(el.attrib['name'][2:],[model.site(s.attrib['site']).id for s in el]) for el in ET.parse(D/'plane.xml').findall('.//tendon/spatial') if el.attrib['name'][2:] in trials[0]['muscles']]
assert len(paths)==12
grav='#163442';colors=['#0076A8','#BE4C18']
@lru_cache(None)
def font(size,bold):return ImageFont.truetype('C:/Windows/Fonts/arial'+('bd' if bold else '')+'.ttf',K*size)
def draw(t):
 im=Image.new('RGB',(K*W,K*H),'white')
 p=ImageDraw.Draw(im)
 def pt(x,y):return (round(x*K),round(y*K))
 def line(x,y,x1,y1,c,w=1):p.line([pt(x,y),pt(x1,y1)],fill=c,width=max(1,round(K*w)))
 def txt(x,y,s,size=15,c=grav,b=True,align='lm'):p.text(pt(x,y),s,font=font(size,b),fill=c,anchor=align)
 txt(23,29,'Li walker    /    Sagittal plane only',25)
 txt(956,29,f'{t:4.2f} s',23,align='rm')
 txt(24,61,'Stage 5    •    Same initial pose, timing, and drive    •    No forward force, vertical lift, or pitch torque',16,'#496573',False)
 line(22,83,958,83,'#b7ced6')
 line(490,99,490,566,'#dbe4e6')
 for col,a in enumerate(trials):
    i=min(len(a['root'])-1,int(round(t*500)));end=col==0 and i==len(a['root'])-1
    x0=col*490
    txt(x0+24,110,['Before ground optimization','After ground optimization'][col],19)
    txt(x0+24,137,'Stopped at 1.682 s   ·   100 mm drop' if end else f"Trunk position   {a['root'][i,0]:+.2f} m",15,'#A5341A' if end else '#486471',False)
    data.qpos[:3]=[a['root'][i,0]-a['root'][0,0],a['root'][i,2]-a['root'][0,2],a['pitch_roll_yaw'][i,0]]
    data.qpos[3:]=a['q'][i]
    mujoco.mj_fwdPosition(model,data)
    assert np.max(abs(data.geom_xpos[G[-4:],2]-a['zfoot'][i]))<1e-8
    x=a['root'][i,0];scale=315
    def proj(P):return np.stack([x0+236+scale*(P[...,0]-x-.35*P[...,1]),512-scale*(P[...,2]+.072*P[...,1])],axis=-1)
    line(x0+24,512,x0+466,512,'#4c6876',1.25)
    for j in range(round(4*x)-4,round(4*x)+5):
        u=x0+236+scale*(.25*j-x)
        if x0+34<u<x0+456:
            line(u,513,u,519,'#647984',1)
            if j%2==0:txt(u,531,f'{j*.25:g}',12,'#506a77',False,'mm')
    txt(x0+460,531,'m',12,'#506a77',False,'mm')
    for side,c,fill in [('L',colors[0],'#badfed'),('R',colors[1],'#f9d5bd'),('',grav,'#d8e2e7')]:
        for k,j in zip(geomnames,G):
            if ('_'+side not in k if side else k!='Root'):continue
            v=proj(data.geom_xpos[j]+(corners*model.geom_size[j])@data.geom_xmat[j].reshape(3,3).T)
            pts=[pt(*v[n]) for n in ConvexHull(v).vertices]
            p.polygon(pts,fill=fill,outline=c,width=K)
            if k=='Root':
                P=proj(data.geom_xpos[j]+np.array([[-.085,0.,0.],[.085,0.,0.]])@data.geom_xmat[j].reshape(3,3).T)
                line(*P[0],*P[1],grav,2)
        if not side:continue
        for name,ids in paths:
            if '_'+side+'_' not in name:continue
            F=a['force'][i,list(a['muscles']).index(name)]
            pts=[pt(*v) for v in proj(data.site_xpos[ids])]
            p.line(pts,fill=c,width=int(K*(.9+min(3,F/220))),joint='curve')
        for k in ['hip','knee','ankle']:
            u,v=proj(data.joint(k+'_'+side).xanchor)
            p.ellipse([pt(u-3,v-3),pt(u+3,v+3)],fill='white',outline=c,width=K)
    for j in range(2):
        force=a['load'][i,2*j:2*j+2].sum()
        xx=x0+24+217*j;c=colors[j]
        txt(xx,558,['Left','Right'][j],14,c)
        line(xx+48,558,xx+139,558,'#e5ecf0',7)
        if force>0:line(xx+48,558,xx+48+91*min(force/1100,1),558,c,7)
        txt(xx+206,558,f'{force:.0f} N',13,c,True,'rm')
 txt(23,596,'Foot loads are sampled every 40 ms. The camera follows the trunk. Floor marks are fixed in the world.',14,'#486471',False)
 return im.resize((W,H),Image.Resampling.LANCZOS)
if __name__=='__main__':
 ims=[draw(t/25.) for t in range(135)]
 ims[54].save(D/'stance_sample.png')
 ims[0].save(D/'motion.gif',append_images=ims[1:],save_all=True,duration=40,loop=0,optimize=True)
 (D/'motion.alt.txt').write_text('Before tuning, the trunk falls backward. After tuning, the two legs make alternating steps. Each line follows the measured muscle path. The force bars show the summed contact load of each foot.')
