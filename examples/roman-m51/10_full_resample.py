"""Bring the three flattened canvases to the reference framing at 0.22"/px (14688x9547); one channel at a time."""
import os
import numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.ndimage import affine_transform
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
B=ROOT; J=B+'/join/'; O=B+'/full'; os.makedirs(O,exist_ok=True)
fl=['f213_flat2.npy','f158_flat.npy','f062_flat2.npy']; g0=np.array([1.078,1.,2.722]); lim=(12,12,25)
src=[np.load(J+f,mmap_mode='r') for f in fl]; H,W=16850,14450; S=13.6; sh=(9547,14688)
C=np.load(HERE+'/ref_affine.npy'); Q=C[:2].T*.625; M=Q/S*10; off=((Q@np.full(2,(1/S-1)/2)+C[2]*.625)+.5)*10-.5
allok=np.ones((H,W),bool)
for c in range(3):
    a=np.empty((H,W),'f4')
    for i in range(0,H,1000):
        z=np.stack([np.asarray(s[i:i+1000])*g for s,g in zip(src,g0)]); o=np.fmax(z[(c+1)%3],z[(c+2)%3])
        x=z[c]; x[(x>5)&(x>lim[c]*np.maximum(o,.05))]=np.nan; ok=np.isfinite(x); allok[i:i+1000]&=ok
        a[i:i+1000]=np.arcsinh(np.where(ok,x,0)/.02)
    a=a[::-1].copy(); out=affine_transform(a,M[::-1,::-1],offset=off[::-1],output_shape=sh,order=3,output='f4'); del a
    np.save(f'{O}/ch{c}.npy',(np.sinh(out)*.02).astype('f4')); del out; print('channel',c,flush=True)
v=affine_transform(allok[::-1].astype('f4'),M[::-1,::-1],offset=off[::-1],output_shape=sh,order=1,output='f4'); np.save(O+'/valid.npy',v); print('ok')
