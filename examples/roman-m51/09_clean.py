"""Clean linear data for rendering (from render2): holes filled, faint smooth red light taken from F158 (F213 too uneven), neutral halo, arm contrast."""
import os
import numpy as np
from scipy.ndimage import gaussian_filter as G,median_filter,label,zoom,binary_dilation
from PIL import Image,ImageDraw
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
B=ROOT+'/colour/'
Y=np.load(B+'lin_ref066.npy'); V=np.load(B+'valid_ref066.npy'); sh=V.shape
# 1. small holes: fill from surroundings + matching grain (gaps between chips stay black)
l,n=label(V<.999); sz=np.bincount(l.ravel()); hole=(sz<400)[l]&(l>0); hole=binary_dilation(hole,iterations=1)&(V>-1)
gap=(V<.999)&~hole; rng=np.random.default_rng(1); w=(~hole&~gap).astype('f4')
ys,xs=np.where(hole)
for c in range(3):
    f=G(Y[c]*w,4)/np.maximum(G(w,4),1e-4); sd=1.48*np.median(abs(np.diff(Y[c][300:500,1500:2500],axis=1)))/1.41
    Y[c][hole]=f[hole]+rng.normal(0,sd,hole.sum())
nd=[]
for c in range(3):   # dark specks: far below their surroundings on smooth light
    md=median_filter(Y[c],7); s_=1.48*median_filter(abs(Y[c]-md),7); q=(Y[c]<md-np.maximum(7*s_,.25*md))&(md>.03)&(V>.5); q=binary_dilation(q)&(Y[c]<md); Y[c][q]=md[q]; nd.append(int(q.sum()))
hl,hn=label(hole); st=0      # holes that are saturated star centres: fill with the star's own brightest rim, not with sky
from scipy.ndimage import find_objects
for j,o in enumerate(find_objects(hl),1):
    o=tuple(slice(max(0,q.start-2),q.stop+2) for q in o); h=hl[o]==j; rim=binary_dilation(h,iterations=2)&~h&~hole[o]
    if rim.sum() and Y[1][o][rim].max()>1.5 and Y[1][o][rim].max()>8*np.median(Y[1][o][rim].min()+.01):
        st+=1
        for c in range(3): Y[c][o][h]=1.3*np.sort(Y[c][o][rim])[-4:].mean()
print('star centres filled',st)
print('filled px',hole.sum(),'dark speck px R G B',nd); V=np.where(hole,1,V)
# 2. smooth (starless) light per channel: median on 3x3-binned, ~27 px
def low(a):
    b=np.pad(a,((0,(-a.shape[0])%3),(0,(-a.shape[1])%3)),'edge'); b=np.median(b.reshape(b.shape[0]//3,3,b.shape[1]//3,3).transpose(0,2,1,3).reshape(b.shape[0]//3,b.shape[1]//3,9),-1)
    m=G(median_filter(b,9),1.2); return zoom(m,3,order=1)[:sh[0],:sh[1]] if (m.shape[0]*3,m.shape[1]*3)==sh else np.pad(zoom(m,3,order=1),((0,3),(0,3)),'edge')[:sh[0],:sh[1]]
Lo=np.stack([low(y) for y in Y]); g=Lo[1]
halo=(g>.03)&(g<.15)&(V>.99); kR=np.median(Lo[0][halo]/g[halo]); kB=np.median(Lo[2][halo]/g[halo]); print('halo R/G %.3f B/G %.3f'%(kR,kB))
t=np.clip(np.log(np.maximum(g,1e-4)/.04)/np.log(.3/.04),0,1); t=t*t*(3-2*t)       # 0 below .04, 1 above .3 MJy/sr
A0=(1-t)*(kR*g-Lo[0]); Y[0]+=A0; Lo[0]+=(1-t)*(kR*g-Lo[0])
u=np.clip(np.log(np.maximum(g,1e-4)/.01)/np.log(.05/.01),0,1); A2=(1-u)*(kB*g-Lo[2]); Y[2]+=A2
yy,xx=np.mgrid[0:sh[0],0:sh[1]]; q=(xx-17)**2+(yy-1369)**2<34**2; Y[0][q]=Y[1][q]*kR
np.save(B+'lin_clean.npy',Y); np.save(B+'valid_clean.npy',V); np.save(B+'low_clean.npy',Lo)
raw=np.load(B+'lin_ref066.npy'); raw[0]+=A0; raw[2]+=A2; rep=(abs(Y-raw)>1e-4+1e-4*abs(Y)).any(0)&~q
np.savez(B+'fix.npz',A0=A0.astype('f4'),A2=A2.astype('f4'),rep=rep,kR=kR); print('replaced px',rep.sum())
