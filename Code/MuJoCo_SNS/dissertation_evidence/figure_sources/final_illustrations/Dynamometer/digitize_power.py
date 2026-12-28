"""Read the mean power series from Aksöz et al. (2019), Fig. 6, p.105.

The original CMYK graphic is read in memory for numerical measurements.
No publication image is used in the new artwork. Coordinates below are
pixel centers of the tick marks, measured from the upper left.
"""
from pathlib import Path
import csv,sys,numpy as np
sys.path.append('D:/Anaconda/Lib/site-packages')
import pymupdf as fitz
w=Path(__file__).resolve().parent
src=Path(sys.argv[1]) if len(sys.argv)>1 else next(Path('D:/Zotero/storage/KGMQFGWK').glob('*.pdf'))
doc=fitz.open(src)
page=doc[5]
asset,=page.get_images()
pixels=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(doc,asset[0]))
assert (pixels.width,pixels.height)==(1750,1214)
r,g,b=np.frombuffer(pixels.samples,dtype=np.uint8).reshape(1214,1750,3).astype(float).transpose(2,0,1)
y,x=np.where((b-np.maximum(r,g))>50)
cols=np.unique(x)
assert np.max(np.diff(cols))==1
xcal=np.array([250,431,611,792.5,974,1156,1336,1517,1698.5])
acal=np.arange(50,131,10)
ycal=np.array([978,802.5,628,451.5,276.5,101.5])
pcal=np.arange(0,51,10)
xx=np.polyfit(xcal,acal,1)
yy=np.polyfit(ycal,pcal,1)
angle=np.polyval(xx,cols)
power=np.polyval(yy,[np.median(y[x==col]) for col in cols])
# Keep the closest measured pixels at the two end points and sample
# the interior at 1 degree. Round to 0.1 W to keep the graphic reproducible.
a=np.r_[angle[0],np.arange(np.ceil(angle.min()),np.floor(angle.max())+1),angle[-1]]
p=np.interp(a,angle,power)
if a[-1]-a[-2]<.2:a,p=np.delete(a,-2),np.delete(p,-2)
with (w/'human_extension.csv').open('w',encoding='utf8',newline='') as f:
    c=csv.writer(f)
    c.writerow(['published_extension_angle_deg','digitized_mean_power_W'])
    c.writerows((f'{q:.1f}',f'{v:.1f}') for q,v in zip(a,p))
print('Source',src)
print('Figure 6. Digital sampling estimate in W. Repeated-cycle mean as a function of angle.')
print('x calibration, deg/pixel then offset',xx,'max residual (deg)',abs(np.polyval(xx,xcal)-acal).max())
print('y calibration, W/pixel then offset',yy,'max residual (W)',abs(np.polyval(yy,ycal)-pcal).max())
print('digitized maximum',max(p), 'W at',a[np.argmax(p)],'deg')
print('article reports 47 W peak and 22 W mean over the extension')
assert abs(max(p)-47)<1
