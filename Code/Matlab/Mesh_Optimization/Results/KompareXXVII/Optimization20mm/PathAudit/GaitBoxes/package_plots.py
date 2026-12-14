"""Assemble the local reading copy with a page guide. No simulation."""
from plots import *
import subprocess,re
def package():
    fig=plt.figure(figsize=(15.4,9))
    def text(x,y,msg,size=11.5,bold=False,col=ink,**kw):
        fig.text(x,y,msg,fontsize=size,color=col,weight='bold' if bold else 'normal',**kw)
    def rule(y,left=.047,right=.95):
        fig.add_artist(Line2D([left,right],[y,y],transform=fig.transFigure,color='#b4cdd4',lw=.8))
    text(.047,.92,'Right-side BPA torque across five OpenSim gait ranges',24,True)
    text(.047,.868,'Gait2392     /     Normal and four crouch motions     /     Isometric capacity at sampled joint angles',13,col=muted)
    rule(.83)
    text(.047,.78,'Reading the plots',15,True)
    text(.047,.733,'Each rectangle covers the minimum and maximum angles of one motion file. Its corners can combine extrema reached at different times.',12)
    text(.047,.695,'The colors show torque on the sampled grid. A box alone cannot establish that the robot reproduced a gait or met its time-varying joint loads.',12)
    text(.047,.657,'The files omit subtalar and metatarsophalangeal (MTP) angles. Those plots show the two measured ankle limits for each file.',12)
    rule(.619)
    text(.047,.565,'Page guide',15,True)
    for i,(a,b) in enumerate([('02','Hip-relative knee landmarks at home'),('03–04','Erector spinae with four and six BPAs'),
        ('05','Semimembranosus and semitendinosus'),('06','Medial gastrocnemius on the AARL model'),
        ('07–08','Gastrocnemius insertions in the two foot frames'),('09','Adductor torque with three target definitions'),
        ('10–36','All 27 routes, ordered by actuator number')]):
        text(.047,.512-i*.044,a,11.8,True,'#106a67');text(.11,.512-i*.044,b)
    text(.522,.565,'Samples beyond the two-axis test limits',15,True)
    for x,title in zip([.522,.652,.746,.855],['Motion','Lumbar','Hip & knee','Knee & ankle']):text(x,.512,title,11,True,'#106a67')
    rr=rows(D/'range_check.csv')
    for i,label in enumerate(labels):
        y=.467-i*.044;text(.522,y,lab[i])
        for x,r in zip([.652,.746,.855],[v for v in rr if v['file']==label+'.mot']):
            text(x,y,r['outside']+' / '+r['samples'])
    text(.522,.239,'Counts refer to pages 3–6. They count recorded samples,',11,col=muted)
    text(.522,.205,'so time spent outside the grid can differ across files.',11,col=muted)
    rule(.168)
    text(.047,.121,'The survey uses maximum isometric force times signed moment arm. The detailed AARL targets also account for active force as muscle length changes.',11.4)
    text(.047,.079,'Page 10 retains the historical 40 mm lumbar comparison. For the 20 mm designs use pages 3–4. Page 9 holds force assumptions fixed across the three targets.',11.4)
    fig.savefig(D/'guide.pdf');plt.close(fig)
    name=D/'Right_side_torque_and_gait.pdf'
    subprocess.run(['pdfunite','guide.pdf','knee_home.pdf','detail.pdf','adductor_margin.pdf','survey.pdf',name.name],cwd=D,check=True)
    txt=subprocess.check_output(['pdftotext',str(name),'-']).decode('utf8')
    pages=txt.rstrip('\f\n').split('\f')
    assert len(pages)==36
    for i,r in enumerate(rows(D/'targets.csv')):
        page=pages[i+9]
        assert r['muscle'].lower() in ' '.join(page.lower().split()),(i,page[:100])
        assert all(label in page for label in lab),i
    assert len(list(D.glob('*.png')))==35
    for png in D.glob('*.png'):
        assert png.with_name(png.stem+'_alt.txt').is_file()
    record('Verified the 36-page PDF, every survey page title, each gait key, and 35 individual PNGs with text alternatives.')
if __name__=='__main__':package()
