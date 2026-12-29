"""First colour version: F062 blue, F158 green, F213 red, reference framing at 0.66"/px."""
import os
import numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.ndimage import affine_transform,gaussian_filter
from PIL import Image
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
B=ROOT; J=B+'/join/'; os.makedirs(B+'/colour',exist_ok=True)
src=[np.load(J+f,mmap_mode='r') for f in('f213_flat2.npy','f158_flat.npy','f062_flat2.npy')]
mk=np.load(HERE+'/galmask.npz')['mask']; H,W=16850//3,14450//3
g0=np.array([1/.9,1,1/.44]); X=np.empty((3,H,W),'f4'); nbad=np.zeros(3,int)
for i in range(0,H,100):
    n=min(100,H-i); a=np.stack([s[i*3:(i+n)*3,:W*3] for s in src])*g0[:,None,None]
    for c,lim in((0,12),(1,12),(2,25)):   # isolated wild pixels in one filter only
        o=np.fmax(a[(c+1)%3],a[(c+2)%3]); q=(a[c]>5)&(a[c]>lim*np.maximum(o,.05)); nbad[c]+=q.sum(); a[c][q]=np.nan
    X[:,i:i+n]=np.nanmean(a.reshape(3,n,3,W,3).transpose(0,1,3,2,4).reshape(3,n,W,9),-1)
print('wild pixels R G B',nbad)
# white = total light of M51 + companion (average spiral galaxy), measured inside the galaxy mask where F158 > 0.1
m=np.kron(mk,np.ones((10,10),bool))[1:3*H:3,1:3*W:3][:H,:W]; ok=m&np.isfinite(X).all(0)&(X[1]>.1)&(X[1]<60)
t=X[:,ok].sum(1); bal=t[1]/t; print('white balance factors R G B on calibrated data',(g0*bal).round(3)); X*=bal[:,None,None]
C=np.load(HERE+'/ref_affine.npy'); A=C[:2].T*.625; S=4320/1080
# out px -> ref px -> small canvas -> 0.66" canvas (x10/3), rows flipped
M=A/S*(10/3); off=(((A@np.full(2,(1/S-1)/2)+C[2]*.625)+.5)*10/3-.5); off[1]+= H-1685*10/3
val=np.isfinite(X).all(0); Y=np.empty((3,2808,4320),'f4')
for c in range(3): Y[c]=affine_transform(np.nan_to_num(X[c])[::-1],M[::-1,::-1],offset=off[::-1],output_shape=(2808,4320),order=1)
V=affine_transform(val[::-1].astype('f4'),M[::-1,::-1],offset=off[::-1],output_shape=(2808,4320),order=1); np.save(B+'/colour/lin_ref066.npy',Y); np.save(B+'/colour/valid_ref066.npy',V)
