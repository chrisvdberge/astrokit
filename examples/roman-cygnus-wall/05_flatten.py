"""Apply the levelling (join/lev_<flt>.npz) at 0.22 arcsec/px. -> join/<flt>_flat.npy, row 0 south, sky 0"""
import sys,glob,re,warnings; warnings.filterwarnings('ignore')
import numpy as np
from detectors import uv,kn,nk,J,B
H=W=4850
if __name__=='__main__':
    for flt in sys.argv[1:]:
        M=np.load(J+f'lev_{flt}.npz'); c=M['c']; m0=float(M['m0']); E=M['E'].tolist(); det=M['det'].tolist(); nE,nD=len(E),len(det); b=np.load(J+f'boxes_{flt}.npz'); C=dict(zip(b['names'].tolist(),b['corners']))
        lv,sl=c[:nE],c[nE:3*nE].reshape(nE,2); pd=c[3*nE:3*nE+nD*2*nk].reshape(nD,2,nk); pe=c[3*nE+nD*2*nk:].reshape(nE,2,nk); sm=np.zeros((H,W),'f4'); sw=np.zeros((H,W),'f4')
        for f in sorted(glob.glob(f'{B}/bin4/{flt}_*.npz')):
            z=np.load(f); x,y=map(int,re.search(r'x(\d+)y(\d+)',f).groups()); ox,oy=(x-52)*1200,(y-70)*1200; q=z['data']; h,w_=q.shape
            w=np.where(np.isfinite(q),np.maximum(z['weight'],0),0); Y,X=np.mgrid[oy:oy+h,ox:ox+w_].astype('f4'); Y=(Y+.5)/10-.5; X=(X+.5)/10-.5; d=np.nan_to_num(q)-m0
            for m,l,s in zip(z['members'],z['level'],z['share']):
                g=s>0
                if not g.any(): continue
                e=re.search(r'_\d\d(\d)\.npz',f)[1]+str(m)[1:]; i=E.index(e); k=det.index(e[4:]); u,v=(np.clip(t,0,1) for t in uv(C[e],X[g],Y[g])); d[g]+=s[g].astype('f4')*(l-lv[i]-sl[i,0]*(u-.5)-sl[i,1]*(v-.5)-np.interp(u,kn,pd[k,0]+pe[i,0])-np.interp(v,kn,pd[k,1]+pe[i,1]))
            t=np.s_[oy:oy+h,ox:ox+w_]; sm[t]+=(d*w).astype('f4'); sw[t]+=w
        a=np.where(sw>0,sm/np.where(sw>0,sw,1),np.nan).astype('f4'); np.save(J+flt+'_flat.npy',a)
        r=np.nanmedian(a.reshape(485,10,485,10).transpose(0,2,1,3).reshape(485,485,100),2)-np.load(J+f'flat_small_{flt}.npy'); print(flt,a.shape,'vs small fit: median %.6f 95%% %.5f'%(np.nanmedian(r),np.nanpercentile(abs(r),95)),'empty %.3f%%'%(100*np.isnan(a).mean()),flush=True)
