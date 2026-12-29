"""Join binned tiles of one filter with ONE sky level per exposure+detector (replaces the pipeline's per-tile matching).
Usage: join.py f158 -> join/<flt>_joined.npy + overlap report"""
import sys,os,glob,re
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
B=ROOT; O=os.path.join(B,'join'); os.makedirs(O,exist_ok=True); flt=sys.argv[1]
T={tuple(map(int,re.search(r'x(\d+)y(\d+)\.npz',f).groups())):dict(np.load(f)) for f in glob.glob(f'{B}/bin4/{flt}_202p46x*.npz')}
keys=sorted(T); E=sorted({str(m) for t in T.values() for m in t['members']}); ei={e:i for i,e in enumerate(E)}
# recorded level(e,tile) = S(e) - c(tile); robust weighted least squares, each entry weighted by its coverage in the tile
R=[];
for j,k in enumerate(keys):
    t=T[k]; cov=np.isfinite(t['data'])[None]*t['share']
    for m,l,a in zip(t['members'],t['level'],cov.mean((1,2))): 
        if a>0.01: R.append((ei[str(m)],j,l,a))
R=np.array(R); n=len(E); A=np.zeros((len(R)+1,n+len(keys))); r=np.arange(len(R)); A[r,R[:,0].astype(int)]=1; A[r,n+R[:,1].astype(int)]=-1; A[-1,:n]=1e-3
y=np.append(R[:,2],0); w=np.sqrt(np.append(R[:,3],1))
for _ in range(30):
    x=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; res=(y-A@x)[:-1]; s=1.4826*np.median(abs(res))+1e-6
    w=np.sqrt(np.append(R[:,3]/np.maximum(1,abs(res)/(2*s)),1))
S=x[:n]-np.median(x[:n])
print('levels:',{e:round(float(v),4) for e,v in zip(E,S)})
if len(sys.argv)>2 and sys.argv[2]=='raw': S=np.zeros(n); flt+='_raw'; print('RAW: pipeline matching removed entirely')
print('exposure+detector levels:',n,'tiles:',len(keys),'level residual MAD %.5f max %.5f'%(s,abs(res).max()))
def fix(k):
    t=T[k]; dl=np.array([l-S[ei[str(m)]] for m,l in zip(t['members'],t['level'])]); return t['data']+np.tensordot(dl,t['share'].astype('f4'),1).astype('f4')
F={k:fix(k) for k in keys}
def rep(G,name):
    o=[]
    for (x_,y_),a in G.items():
        for q,s1,s2 in (((x_+1,y_),np.s_[:,1200:],np.s_[:,:50]),((x_,y_+1),np.s_[1200:,:],np.s_[:50,:])):
            if q in G:
                d=G[q][s2]-a[s1]; d=d[np.isfinite(d)]
                if d.size>2000: o.append((np.median(d),np.percentile(abs(d),95)))
    o=np.array(o); print('%-9s %d overlaps: typical step %.5f, worst step %.5f, typical 95%% pixel %.5f'%(name,len(o),np.median(abs(o[:,0])),abs(o[:,0]).max(),np.median(o[:,1])))
rep({k:T[k]['data'] for k in keys},'pipeline'); rep(F,'global')
x0,x1=min(k[0] for k in keys),max(k[0] for k in keys); y0,y1=min(k[1] for k in keys),max(k[1] for k in keys)
sm=np.zeros(((y1-y0)*1200+1250,(x1-x0)*1200+1250),'f4'); ct=np.zeros(sm.shape,'u1')
for (a,b_),d in F.items():
    v=np.s_[(b_-y0)*1200:(b_-y0)*1200+1250,(a-x0)*1200:(a-x0)*1200+1250]; g=np.isfinite(d); sm[v]+=np.where(g,d,0); ct[v]+=g
with np.errstate(all='ignore'): sm/=ct
np.save(f'{O}/{flt}_joined.npy',sm); print('canvas',sm.shape,'x',x0,x1,'y',y0,y1,'NaN %.3f'%np.isnan(sm).mean())
