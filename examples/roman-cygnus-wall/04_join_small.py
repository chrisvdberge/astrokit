"""1/10-size (2.2 arcsec/px) join per filter, origin tile x52y70. raw = pipeline sky put back, pipe = as delivered.
-> join/small_<flt>.npz"""
import sys,os,glob,re,warnings; warnings.filterwarnings('ignore')
import numpy as np
B=os.environ['ROMAN_WALL']; os.makedirs(B+'/join',exist_ok=True)
X0,Y0,H,W=52,70,4*120+5,4*120+5
def bl(a): h,w=a.shape; return a.reshape(h//10,10,w//10,10).transpose(0,2,1,3).reshape(h//10,w//10,100)
for flt in sys.argv[1:]:
    raw=np.zeros((H,W));pipe=np.zeros((H,W));sw=np.zeros((H,W));P={}
    for f in sorted(glob.glob(f'{B}/bin4/{flt}_*.npz')):
        z=np.load(f); x,y=map(int,re.search(r'x(\d+)y(\d+)',f).groups()); pz=re.search(r'_\d\d(\d)\.npz',f)[1]; oy,ox=(y-Y0)*120,(x-X0)*120
        d=z['data']; s=z['share'].astype('f4'); w=np.where(np.isfinite(d),np.maximum(z['weight'],0),0); r=d+np.tensordot(z['level'].astype('f4'),s,1)
        a,p,ww=np.nanmedian(bl(r),2),np.nanmedian(bl(d),2),bl(w).mean(2); ww=np.where((np.isfinite(bl(d)).mean(2)>.5)&(ww>0),ww,0)
        v=np.s_[oy:oy+125,ox:ox+125]; raw[v]+=np.nan_to_num(a)*ww; pipe[v]+=np.nan_to_num(p)*ww; sw[v]+=ww
        for m,c in zip(z['members'],s): P.setdefault(pz+str(m)[1:],np.zeros((H,W)))[v]+=bl(c).mean(2)*ww
    n=sorted(P); g=np.where(sw>0,sw,np.nan)
    np.savez_compressed(f'{B}/join/small_{flt}.npz',raw=(raw/g).astype('f4'),pipe=(pipe/g).astype('f4'),weight=sw.astype('f4'),P=np.nan_to_num(np.stack([P[k] for k in n])/g).astype('f4'),names=np.array(n))
    q=raw/g; print(flt,'exp+det',len(n),'filled %.1f%%'%(100*(sw>0).mean()),'raw pct 1/50/99',np.nanpercentile(q,[1,50,99]).round(3),flush=True)
