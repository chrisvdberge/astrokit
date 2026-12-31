"""The eastern tiles (339m21) lie on another sky grid, turned about 1.2 degrees.  Drop every full-size pixel straight into
the 4x4 bins of the western grid (336m21): a plain mean, no interpolation, so no ringing around sharp stars.
Usage: ROMAN_HELIX=folder with coadd_L3/ python two_sky_grids.py f062 ...  The tiles of the main grid are binned as in ../roman-cygnus-wall/02_bin_tiles.py.
Canvas origin = lower-left corner of tile x25y50.  -> bin4/east_<flt>_x..y...npz with ox,oy (0.22 arcsec px, multiples of 10)"""
import sys,os,glob,re,warnings; warnings.filterwarnings('ignore')
import numpy as np, asdf
B=os.environ['ROMAN_HELIX']; os.makedirs(B+'/bin4',exist_ok=True); r=np.radians; S=r(1.5277777777777777e-05)
RW,DW,RE,DE=335.7692307692308,-21.037221256036844,339.2307692307692,-21.037221256036844; XR,YR=122499.5,2499.5
def gnom(A,E,a0,d0):
    c=np.sin(d0)*np.sin(E)+np.cos(d0)*np.cos(E)*np.cos(A-a0); return np.cos(E)*np.sin(A-a0)/c,(np.cos(d0)*np.sin(E)-np.sin(d0)*np.cos(E)*np.cos(A-a0))/c
def inv(X,Y,a0,d0):
    q=np.sqrt(1+X*X+Y*Y); E=np.arcsin((np.sin(d0)+Y*np.cos(d0))/q); return a0+np.arctan2(X,np.cos(d0)-Y*np.sin(d0)),E
def canvas(x,y,xr,yr):
    A,E=inv(-(x-xr)*S,(y-yr)*S,r(RE),r(DE)); X,Y=gnom(A,E,r(RW),r(DW)); return -X/S+XR,Y/S+YR
if __name__=='__main__':
    yy,xx=np.mgrid[0:5000,0:5000].astype('f8')
    for flt in sys.argv[1:]:
        for f in sorted(glob.glob(f'{B}/coadd_L3/*_339m21*_{flt}_coadd.asdf')):
            k=re.search(r'x\d+y\d+',f)[0]; o=f'{B}/bin4/east_{flt}_{k}.npz'
            if os.path.exists(o): continue
            with asdf.open(f) as a:
                R=a['roman']; m=R['meta']; w=m['wcsinfo']; d=np.array(R['data'],'f4'); wt=np.array(R['weight'],'f4'); e=np.array(R['err'],'f4'); c=np.array(R['context'])
                mem=[''.join(re.search(r'_(\d{4})_(wfi\d+)',t).groups()) for t in m['resample']['members']]; lev=np.array([0. if t is None else float(t) for t in m['individual_image_meta']['background']['level']])
            assert abs(w['ra_ref']-RE)<1e-9 and abs(w['dec_ref']-DE)<1e-9
            X,Y=canvas(xx,yy,w['x_ref'],w['y_ref']); i=np.floor((X+.5)/4).astype('i4'); j=np.floor((Y+.5)/4).astype('i4'); del X,Y
            ox,oy=i.min()//10*10,j.min()//10*10; nx,ny=(i.max()//10*10+10-ox),(j.max()//10*10+10-oy); g=((j-oy)*nx+(i-ox)).ravel(); N=nx*ny
            b=lambda v:np.bincount(g,v.ravel(),N).reshape(ny,nx); ok=np.isfinite(d)&(wt>0)&np.isfinite(e); n=b(ok); tot=b(np.ones_like(d))
            bit=lambda t:(c[t//32]>>np.uint32(t%32))&1; nb=sum(bit(t).astype('f4') for t in range(len(mem)))
            with np.errstate(all='ignore'):
                q=b(np.where(ok,d,0))/n; s=np.sqrt(b(np.where(ok,e*e,0)))/n; W=b(np.where(ok,wt,0))/tot
                sh=np.stack([np.nan_to_num(b(np.where(ok&(nb>0),bit(t)/nb,0))/n) for t in range(len(mem))])
            q[(n<8)|(tot<12)]=np.nan; W=np.nan_to_num(W)
            np.savez(o,data=q.astype('f4'),err=s.astype('f4'),weight=W.astype('f4'),share=sh.astype('f2'),level=lev,members=np.array(mem),ox=ox,oy=oy)
            print(flt,k,'origin',ox,oy,'size',nx,ny,'median %.4f'%np.nanmedian(q),flush=True)
