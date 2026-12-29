"""Background recipe for one filter (as agreed on F158): drop the pipeline sky matching, fit one offset per detector plus
a degree-2 surface on empty sky (galmask.npz hides M51, companion, plume), write join/model_<flt>.npz + check image.
Usage: background.py f062   (needs join/<flt>_raw_joined.npy from 'join.py <flt> raw')"""
import sys,os,glob,re,warnings; warnings.filterwarnings('ignore')
import numpy as np
from PIL import Image
from scipy.ndimage import affine_transform
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
H0,B=HERE,ROOT; flt=sys.argv[1]
a=np.load(f'{B}/join/{flt}_raw_joined.npy',mmap_mode='r'); H,W=a.shape[0]//10,a.shape[1]//10; assert (H,W)==(1685,1445),(H,W)
m=np.empty((H,W),'f4')
for i in range(H): m[i]=np.nanmedian(np.asarray(a[i*10:i*10+10,:W*10]).reshape(10,W,10).transpose(1,0,2).reshape(W,-1),1)
mask=np.load(f'{H0}/galmask.npz')['mask']; P={}
for f in glob.glob(f'{B}/bin4/{flt}_202p46x*.npz'):
    x,y=map(int,re.search(r'x(\d+)y(\d+)\.npz',f).groups()); z=np.load(f); s=z['share'].astype('f4').reshape(-1,125,10,125,10).mean((2,4))
    v=np.s_[(y-63)*120:(y-63)*120+125,(x-44)*120:(x-44)*120+125]
    for e,c in zip(z['members'],s): q=P.setdefault(str(e),np.zeros((H,W),'f4'))[v]; q[:]=np.maximum(q,c[:q.shape[0],:q.shape[1]])
det=sorted({e[4:] for e in P}); tot=sum(P.values()); P=np.stack([sum(v for e,v in P.items() if e[4:]==d) for d in det])/np.maximum(tot,1e-3)
D=lambda X,Y,n=2:np.stack([X**i*Y**j for i in range(n+1) for j in range(n+1-i)],-1)
T=[];XY=[];Q=[]
for i in range(0,H-20,20):
  for j in range(0,W-20,20):
    s=np.s_[i:i+20,j:j+20]; t=m[s]; ok=np.isfinite(t)&~mask[s]
    if ok.sum()<240 or tot[s].min()<.9: continue
    v=t[ok]
    for _ in range(6): md=np.median(v); sd=1.4826*np.median(abs(v-md)); v=v[(v<md+2*sd)&(v>md-3*sd)]
    T.append(np.median(v)); XY.append((j+10,i+10)); Q.append(P[(slice(None),)+s].reshape(len(det),-1)[:,ok.ravel()].mean(1))
T=np.array(T);XY=np.array(XY);Q=np.array(Q); A=np.c_[D(XY[:,0]/W*2-1,XY[:,1]/H*2-1),Q]; k=6
L=np.zeros((len(det),A.shape[1])); L[:,k:]=np.eye(len(det))*.5; w=np.ones(len(T))
c0=np.median(T)
for _ in range(25):
    c=np.linalg.lstsq(np.r_[A*w[:,None],L],np.r_[T*w,np.zeros(len(L))],rcond=None)[0]; r=T-A@c; s=1.4826*np.median(abs(r)); w=np.sqrt(1/np.maximum(1,abs(r)/(2*s)))
print(f'{flt}: sky {c0:.4f}, blocks {len(T)}, spread before {1.4826*np.median(abs(T-c0)):.5f} after {s:.5f} ({100*s/c0:.2f}% of sky), 95% within {np.percentile(abs(r),95):.5f}')
print('  detector offsets % of sky',{d:round(float(100*o/c0),1) for d,o in zip(det,c[k:])})
np.savez(f'{B}/join/model_{flt}.npz',poly=c[:k],det=np.array(det),off=c[k:])
y,x=np.mgrid[0:H,0:W]; d=m-D(x/W*2-1,y/H*2-1)@c[:k]-np.tensordot(c[k:],P,1); np.save(f'{B}/join/{flt}_flat_small.npy',d.astype('f4'))
C=np.load(f'{H0}/ref_affine.npy'); M=(C[:2].T*.625)/1.5; q=affine_transform(d[::-1],M[::-1,::-1],offset=(C[2]*.625)[::-1],output_shape=(1053,1620),order=0,cval=np.nan)
g=lambda x0,x1,y0,y1:float(np.nanpercentile(q[y0:y1,x0:x1],35)); print('  plume above nearby sky %.5f'%(g(225,275,340,400)-(g(100,150,340,400)+g(340,390,300,340))/2))
b=np.nanpercentile(q.reshape(351,3,540,3).transpose(0,2,1,3).reshape(351,540,9),35,axis=2); lo,hi=-.038*c0,.076*c0
Image.fromarray((np.nan_to_num(np.clip((b-lo)/(hi-lo),0,1))*255).astype('u1')).resize((1620,1053),0).save(f'{B}/join/{flt}_flat_check.png')
