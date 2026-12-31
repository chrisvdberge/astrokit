"""Level every detector without a mask for the nebula. The small join (sky put back) is fitted as
  a free smooth map (sky + nebula, one node every 6 px) + level and slope per exposure+detector + a profile across and along each detector.
Detector edges are sharp and gas is not, so the two can be told apart. Only stars are left out.
With empty sky in the frame, pull the smooth map to one level there (raise SKY for those nodes); this field has none.
Usage: detectors.py f062 ...  -> join/lev_<flt>.npz, join/flat_small_<flt>.npy"""
import sys,os,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.sparse import csr_matrix,coo_matrix,hstack,vstack,identity,kron,diags,block_diag
from scipy.sparse.linalg import lsqr
from scipy.ndimage import maximum_filter,median_filter
B=os.environ['ROMAN_WALL']; J=B+'/join/'; G,LAM,SKY=6,1.,.002; EP=float(os.environ.get('EP','5'))
kn=np.r_[0,.01,.025,.05,.08,.12,.18,.26,.36,.5]; kn=np.r_[kn,1-kn[-2::-1]]; nk=len(kn)
def uv(c,X,Y):
    M=np.linalg.lstsq(np.c_[c,np.ones(4)],np.array([[0,0],[1,0],[1,1],[0,1.]]),rcond=None)[0]; return M[0,0]*X+M[1,0]*Y+M[2,0],M[0,1]*X+M[1,1]*Y+M[2,1]
def chips(P,E,C,det,yy,xx):
    """columns: level[E], slope u,v[E], profile[det,2,nk], extra profile[E,2,nk]"""
    n=len(yy); nE=len(E); I=[];K=[];V=[]
    for j,(q,e) in enumerate(zip(P,E)):
        w=q[yy,xx]; g=np.where(w>.005)[0]; w=w[g]; u,v=(np.clip(t,0,1) for t in uv(C[e],xx[g],yy[g])); I+=[g,g,g];K+=[g*0+j,g*0+nE+2*j,g*0+nE+2*j+1];V+=[w,w*(u-.5),w*(v-.5)]; d=det.index(e[4:])
        for ax,t in enumerate((u,v)):
            i=np.clip(np.searchsorted(kn,t,'right')-1,0,nk-2); f=(t-kn[i])/(kn[i+1]-kn[i]); c0=3*nE+(d*2+ax)*nk; c1=3*nE+len(det)*2*nk+(j*2+ax)*nk; I+=[g]*4;K+=[c0+i,c0+i+1,c1+i,c1+i+1];V+=[w*(1-f),w*f]*2
    return csr_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(K))),shape=(n,3*nE+(len(det)+nE)*2*nk))
if __name__=='__main__':
    for flt in sys.argv[1:]:
        z=np.load(J+f'small_{flt}.npz'); a=z['raw'].astype('f8'); P=z['P']; E=z['names'].tolist(); H,W=a.shape; b=np.load(J+f'boxes_{flt}.npz'); C=dict(zip(b['names'].tolist(),b['corners'])); det=sorted({e[4:] for e in E})
        d=z['pipe']-median_filter(np.nan_to_num(z['pipe'],nan=np.nanmedian(z['pipe'])),15); sd=1.48*np.nanmedian(abs(d)); ok=np.isfinite(a)&(P.sum(0)>.98)&~maximum_filter(np.nan_to_num(d)>8*sd,3)
        y,x=np.where(ok); v=a[ok]; n=len(v); gy,gx=H//G+2,W//G+2; fy,fx=y/G,x/G; j,i=fy.astype(int),fx.astype(int); u,t=fy-j,fx-i; k=np.arange(n)
        S=coo_matrix((np.r_[(1-u)*(1-t),(1-u)*t,u*(1-t),u*t],(np.r_[k,k,k,k],np.r_[j*gx+i,j*gx+i+1,(j+1)*gx+i,(j+1)*gx+i+1])),(n,gy*gx)).tocsr()
        A=chips(P,E,C,det,y,x); nE=len(E); d2=lambda m:diags([1,-2,1],[0,1,2],shape=(m-2,m))
        R1=vstack([LAM*kron(identity(gy),d2(gx)),LAM*kron(d2(gy),identity(gx)),diags(np.full(gy*gx,SKY))])
        R2=diags(np.r_[np.full(nE,1.),np.full(2*nE,8.),np.full(len(det)*2*nk,2.),np.full(nE*2*nk,EP)])
        m0=np.median(v); w=np.ones(n); M0=hstack([S,A]).tocsr(); R=block_diag([R1,R2]).tocsr(); nz=np.zeros(R.shape[0])
        for it in range(6):
            s=lsqr(vstack([diags(w)@M0,R]).tocsr(),np.r_[w*(v-m0),nz],iter_lim=1200,atol=1e-9,btol=1e-9)[0]; q=v-m0-M0@s; md=np.median(q); sg=1.48*np.median(abs(q-md)); w=1/np.maximum(1,abs(q-md)/(2*sg)); w[q-md>5*sg]*=.2
        c=s[gy*gx:]; Yy,Xx=np.mgrid[0:H,0:W]; f=a-m0-(chips(P,E,C,det,Yy.ravel(),Xx.ravel())@c).reshape(H,W); np.savez(J+f'lev_{flt}.npz',c=c,m0=m0,E=np.array(E),det=np.array(det),kn=kn); np.save(J+f'flat_small_{flt}.npy',f.astype('f4'))
        print(flt,'sky %.4f level spread %.4f slope %.4f profile %.4f leftover %.5f'%(m0,c[:nE].std(),c[nE:3*nE].std(),c[3*nE:].std(),sg),flush=True)
