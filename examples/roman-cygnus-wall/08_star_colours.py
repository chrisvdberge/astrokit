"""How bright is the typical star in each filter? Aperture photometry on the repaired filters; the numbers go into W in 09_look.py and into the
F184/F213 match in 06_repair.py. "White" is then the typical star of this field, not a star like the Sun: dust reddens most stars here."""
import os,numpy as np
from scipy.ndimage import maximum_filter,median_filter,zoom
B=os.environ['ROMAN_WALL']; FL=('f062','f106','f184','f213'); I={f:np.load(f'{B}/join/{f}_flat.npy') for f in FL}; H,W=I['f106'].shape
g=np.nan_to_num(I['f106']); d=g-zoom(median_filter(g[::10,::10],15),10,order=1)[:H,:W]; sg=1.48*np.median(abs(d))
y,x=np.nonzero((d==maximum_filter(d,13))&(d>40*sg)); k=(x>20)&(y>20)&(x<W-21)&(y<H-21); y,x=y[k],x[k]
yy,xx=np.mgrid[-14:15,-14:15]; r=np.hypot(xx,yy); ap=r<=5; an=(r>9)&(r<=14); F={f:np.zeros(len(x)) for f in FL}; bad=np.zeros(len(x),bool)
for f in FL:
    for i,(a,b) in enumerate(zip(y,x)):
        s=I[f][a-14:a+15,b-14:b+15]; bad[i]|=not np.isfinite(s).all() or s[14,14]<.6*s[12:17,12:17].max()   # missing or damaged centre
        F[f][i]=(s[ap]-np.nanmedian(s[an])).sum()
ok=~bad&np.all([F[f]>0 for f in FL],0); lo,hi=np.percentile(F['f106'][ok],[50,97]); ok&=(F['f106']>lo)&(F['f106']<hi); print('stars used',int(ok.sum()),'of',len(x))
for f in FL: q=F[f][ok]/F['f106'][ok]; print(f,'/ f106: median %.3f, middle two thirds %.3f to %.3f'%(np.median(q),*np.percentile(q,[16,84])))
