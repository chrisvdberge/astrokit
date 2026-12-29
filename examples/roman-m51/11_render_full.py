"""Full-size render (14688x9547) of the agreed look: per-pixel tone on the 0.22"/px data, smooth fields from the preview."""
import os
from look import *
import look
from scipy.ndimage import median_filter
import tifffile
from scipy.ndimage import affine_transform,binary_dilation
from PIL import Image,ImageCms
F=ROOT+'/full/'; Yp=np.load(B+'lin_clean.npy'); Vp=np.load(B+'valid_clean.npy'); g=np.load(B+'low_clean.npy')[1]; X=np.load(B+'fix.npz')
P=fields(Yp,g,.6); look.KC=.4; dots=0; Z={**P,'A0':X['A0'],'A2':X['A2'],'rep':binary_dilation(X['rep']).astype('f4'),'V':Vp,'Y0':Yp[0],'Y1':Yp[1],'Y2':Yp[2]}
ch=[np.load(F+f'ch{c}.npy',mmap_mode='r') for c in range(3)]; val=np.load(F+'valid.npy',mmap_mode='r'); H,W=val.shape; r=3.4; rng=np.random.default_rng(2)
tmp=F+'M51_Roman_full_16bit.tif'; out=tifffile.memmap(tmp,shape=(H,W,3),dtype='u2',photometric='rgb',metadata=None,extratags=[(34675,7,len(ImageCms.ImageCmsProfile(ImageCms.createProfile('sRGB')).tobytes()),ImageCms.ImageCmsProfile(ImageCms.createProfile('sRGB')).tobytes(),True)])
sd=[float(1.48*np.median(abs(np.diff(ch[c][1200:1700,5000:8000],axis=1)))/1.41) for c in range(3)]; print('noise per px (R,G,B)',np.round(sd,4))
yy,xx=np.mgrid[0:1,0:W]
for i in range(0,H,400):
    n=min(400,H-i); up=lambda a:affine_transform(a,[1/r,1/r],offset=[(i+.5)/r-.5,.5/r-.5],output_shape=(n,W),order=1,mode='nearest',output='f4')
    U={k:up(np.asarray(v,'f4')) for k,v in Z.items()}
    p0,p1=max(0,i-4),min(H,i+n+4); Y=[]
    for c in ch:                                   # black dots: single pixels far below their neighbours
        z=np.asarray(c[p0:p1]).astype('f4'); m=median_filter(z,5); s_=np.maximum(1.48*median_filter(abs(z-m),5),.004); q=(z<m-6*s_)&(z<.6*m)&(m>.03); core=q[i-p0:i-p0+n]; dots+=int(core.sum())
        q=binary_dilation(q)&(z<m); z[q]=m[q]; Y.append(z[i-p0:i-p0+n])
    Y=np.stack(Y); Y[0]+=U['A0']; Y[2]+=U['A2']; v=np.asarray(val[i:i+n])
    y=(np.arange(i,i+n)[:,None]+.5)/r-.5; x=(np.arange(W)[None]+.5)/r-.5; q=(x-17)**2+(y-1369)**2<34**2; Y[0][q]=Y[1][q]*float(X['kR'])
    inside=U['V']>.995; bad=inside&(binary_dilation(v<.999,iterations=2)|(U['rep']>.5))
    for c in range(3): Y[c][bad]=U[f'Y{c}'][bad]+rng.normal(0,sd[c]*.8,int(bad.sum()))
    vv=np.where(inside,1,np.minimum(v,U['V'])); o=tone(Y,vv,U); out[i:i+n]=(o.transpose(1,2,0)*65535+.5).astype('u2')
out.flush(); print('black dots repaired',dots,'done',(H,W))
