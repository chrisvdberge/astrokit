"""Test: is the leftover background fixed to detector position? Fit per detector a profile across + along the chip
(reference framing) on masked sky, after the agreed background fit; check it on a dither that was not used."""
import sys,os,glob,re,warnings; warnings.filterwarnings('ignore')
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import lsqr
from scipy.ndimage import affine_transform
from PIL import Image
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
H0,B=HERE,ROOT; H,W=1685,1445
C=np.load(H0+'/ref_affine.npy'); M=(C[:2].T*.625)/1.5; SH=(1053,1620)
R=lambda a,o=0,c=np.nan: affine_transform(a[::-1].astype('f4'),M[::-1,::-1],offset=(C[2]*.625)[::-1],output_shape=SH,order=o,cval=c)
bn=lambda a,f:f(a.reshape(351,3,540,3).transpose(0,2,1,3).reshape(351,540,9),axis=2)
mask=R(np.load(H0+'/galmask.npz')['mask'],0,1)>.5; NK=21
def run(flt):
    d=R(np.load(f'{B}/join/{flt}_flat_small.npy')); d=np.where(mask,np.nan,d)
    P={}
    for f in glob.glob(f'{B}/bin4/{flt}_202p46x*.npz'):
        x,y=map(int,re.search(r'x(\d+)y(\d+)\.npz',f).groups()); z=np.load(f); s=z['share'].astype('f4').reshape(-1,125,10,125,10).mean((2,4))
        v=np.s_[(y-63)*120:(y-63)*120+125,(x-44)*120:(x-44)*120+125]
        for e,c in zip(z['members'],s): q=P.setdefault(str(e),np.zeros((H,W),'f4'))[v]; q[:]=np.maximum(q,c[:q.shape[0],:q.shape[1]])
    b=bn(d,lambda a,axis:np.nanpercentile(a,40,axis=axis)); n=bn(np.isfinite(d),np.sum); E=sorted(P); det=sorted({e[4:] for e in E}); exps=sorted({e[:4] for e in E})
    S={}; U={}; BX={}
    for e in E:
        s=np.nan_to_num(bn(R(P[e],0,0),np.mean)); S[e]=s; yy,xx=np.where(s>.15); a0,a1=np.percentile(xx,[.3,99.7]); b0,b1=np.percentile(yy,[.3,99.7])
        BX[e]=(a0,a1,b0,b1); U[e]=(np.clip((np.arange(540)-a0)/(a1-a0),0,1),np.clip((np.arange(351)-b0)/(b1-b0),0,1))
    tot=sum(S.values()); ok=(n>=7)&np.isfinite(b)&(tot>.95)
    base=np.nanmedian(b[ok]); s0=1.4826*np.median(abs(b[ok]-base)); ok&=(b-base<4*s0)&(b-base>-6*s0)
    # knots packed towards the edges
    k=np.r_[0,.01,.025,.05,.08,.12,.18,.26,.36,.5]; k=np.r_[k,1-k[-2::-1]]; nk=len(k)
    def design(sel):
        I,J,V=[],[],[]; yy,xx=np.where(sel); r=np.arange(len(yy))
        for e in E:
            di=det.index(e[4:]); w=S[e][yy,xx]/tot[yy,xx]; g=w>.01
            for ax,u in ((0,U[e][0][xx]),(1,U[e][1][yy])):
                i=np.clip(np.searchsorted(k,u[g],'right')-1,0,nk-2); t=(u[g]-k[i])/(k[i+1]-k[i]); c0=(di*2+ax)*nk
                I+= [r[g],r[g]]; J+=[c0+i,c0+i+1]; V+=[w[g]*(1-t),w[g]*t]
        return sp.csr_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J))),shape=(len(yy),len(det)*2*nk))
    def fit(sel):
        A=design(sel); y=b[sel]-base; w=np.ones(len(y)); lam=3.
        for _ in range(6):
            c=lsqr(sp.vstack([sp.diags(w)@A,lam*sp.eye(A.shape[1])]).tocsr(),np.r_[w*y,np.zeros(A.shape[1])],iter_lim=300)[0]; r=y-A@c; s=1.4826*np.median(abs(r-np.median(r))); w=np.sqrt(1/np.maximum(1,abs(r)/(1.5*s)))
        return c
    spread=lambda v:1.4826*np.median(abs(v-np.median(v)))
    out=[]
    for x in exps:
        only=sum(S[e] for e in E if e[:4]==x)/tot
        te=ok&(only>.95); tr=ok&(only<.05); c=fit(tr); v=b[te]-base; r=v-design(te)@c
        # edge pixels = within 6% of a chip edge
        ed=np.zeros(b.shape,bool)
        for e in E:
            if e[:4]==x: a=np.minimum(U[e][0],1-U[e][0])[None]; q=np.minimum(U[e][1],1-U[e][1])[:,None]; ed|=(S[e]>.5)&(np.minimum(a,q)<.06)
        g=ed[te]; out.append((te.sum(),spread(v),spread(r),spread(v[g]),spread(r[g])))
    print(flt,'held-out dither (n, spread before, after | chip edges before, after):'); [print('   %d  %.5f -> %.5f | %.5f -> %.5f'%o) for o in out]
    c=fit(ok); np.savez(f'{B}/join/edge_{flt}.npz',c=c.reshape(len(det),2,nk),k=k,det=np.array(det),E=np.array(E),box=np.array([BX[e] for e in E]))
    allp=tot>.3; mod=np.zeros(b.shape); mod[allp]=design(allp)@c
    f=np.nan_to_num(bn(R(np.load(f'{B}/join/{flt}_flat_small.npy')),lambda a,axis:np.nanpercentile(a,35,axis=axis)),nan=-9)
    print('   all sky blocks spread %.5f -> %.5f; model range 1-99%% %.5f..%.5f'%(spread(b[ok]),spread((b-mod)[ok]),*np.percentile(mod[allp],[1,99])))
    # fraction of the plume signal the correction would take away
    pl=lambda a:np.median(a[113:133,75:92])-(np.median(a[113:133,33:50])+np.median(a[100:113,113:130]))/2
    print('   plume above sky %.5f -> %.5f'%(pl(f),pl(f-mod)))
    lo,hi=-6*.0008,12*.0008
    if flt=='f213': lo,hi=lo*4,hi*4
    im=[np.clip((g-lo)/(hi-lo),0,1) for g in (f,np.where(f>-5,f-mod,-9))]
    Image.fromarray((np.vstack([im[0],np.ones((6,540)),im[1]])*255).astype('u1')).resize((1080,1416),0).save(f'{B}/join/{flt}_edge_test.png')
for f in sys.argv[1:]: run(f)
