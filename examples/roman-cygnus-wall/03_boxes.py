"""Corners of every exposure+detector on the canvas (small px), from s_region. Name = last digit of the pass + exposure + detector,
because two passes use the same exposure numbers. -> join/boxes_<flt>.npz"""
import asdf,glob,re,sys,os,warnings; warnings.filterwarnings('ignore')
import numpy as np
B=os.environ['ROMAN_WALL']; os.makedirs(B+'/join',exist_ok=True)
def gnom(A,E,a0,d0):
    c=np.sin(d0)*np.sin(E)+np.cos(d0)*np.cos(E)*np.cos(A-a0); return np.cos(E)*np.sin(A-a0)/c,(np.cos(d0)*np.sin(E)-np.sin(d0)*np.cos(E)*np.cos(A-a0))/c
for flt in sys.argv[1:]:
    D={}
    for f in sorted(glob.glob(f'{B}/coadd_L3/*_{flt}_coadd.asdf')):
        g=re.search(r'_v\d+(\d)_\d+[pm]\d+x(\d+)y(\d+)_',f); x,y=int(g[2]),int(g[3])
        with asdf.open(f) as a:
            m=a['roman']['meta']; w=m['wcsinfo']; S=np.radians(w['pixel_scale_ref']); I=m['individual_image_meta']; XR,YR=w['x_ref']+(x-52)*4800,w['y_ref']+(y-70)*4800
            for n,s in zip(I['basic']['filename'],I['wcsinfo']['s_region']):
                k=g[1]+''.join(re.search(r'_\d(\d{3})_(wfi\d+)',str(n)).groups()); q=np.array(re.findall(r'-?\d+\.\d+',str(s)),float)[:8].reshape(4,2)
                X,Y=gnom(*np.radians(q.T),np.radians(w['ra_ref']),np.radians(w['dec_ref'])); D.setdefault(k,[]).append(np.c_[(-X/S+XR+.5)/40-.5,(Y/S+YR+.5)/40-.5])
    n=sorted(D); C=np.stack([np.mean(D[k],0) for k in n]); print(flt,len(n),'spread %.3f px'%max(np.ptp(np.array(D[k]),0).max() for k in n),'range',C.min((0,1)).round(),C.max((0,1)).round(),flush=True); np.savez(f'{B}/join/boxes_{flt}.npz',names=np.array(n),corners=C)
