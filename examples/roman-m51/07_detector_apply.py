"""Subtract the per-detector edge/gradient profiles (join/edge_<flt>.npz) from the flattened canvas at 0.22"/px.
Usage: edge_apply.py f062 -> join/<flt>_flat2.npy"""
import sys,os,glob,re
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
H0,B=HERE,ROOT; flt=sys.argv[1]
m=np.load(f'{B}/join/edge_{flt}.npz'); k=m['k']; det=m['det'].tolist(); E=m['E'].tolist(); C=np.load(H0+'/ref_affine.npy')
Mi=np.linalg.inv((C[:2].T*.625)/1.5); o=C[2]*.625
H,W=16850,14450; sm=np.zeros((H,W),'f4'); ct=np.zeros((H,W),'u1')
for f in glob.glob(f'{B}/bin4/{flt}_202p46x*.npz'):
    x,y=map(int,re.search(r'x(\d+)y(\d+)\.npz',f).groups()); z=np.load(f); x0,y0=(x-44)*1200,(y-63)*1200
    xs=(x0+np.arange(1250)+.5)/10-.5-o[0]; yf=1684-((y0+np.arange(1250)+.5)/10-.5)-o[1]
    bx=((Mi[0,0]*xs[None]+Mi[0,1]*yf[:,None])-1)/3; by=((Mi[1,0]*xs[None]+Mi[1,1]*yf[:,None])-1)/3
    q=np.zeros((1250,1250),'f4')
    for e,s in zip(z['members'],z['share']):
        i=E.index(str(e)); p=m['c'][det.index(str(e)[4:])]; a0,a1,b0,b1=m['box'][i]; g=s>0
        if g.any(): q[g]+=s[g]*(np.interp((bx[g]-a0)/(a1-a0),k,p[0])+np.interp((by[g]-b0)/(b1-b0),k,p[1]))
    v=np.s_[y0:y0+1250,x0:x0+1250]; g=np.isfinite(z['data']); sm[v]+=np.where(g,q,0); ct[v]+=g
a=np.load(f'{B}/join/{flt}_flat.npy',mmap_mode='r'); out=np.lib.format.open_memmap(f'{B}/join/{flt}_flat2.npy','w+','f4',(H,W)); S=np.empty((1685,1445),'f4')
for i in range(0,H,10):
    with np.errstate(all='ignore'): r=a[i:i+10]-sm[i:i+10]/ct[i:i+10]
    out[i:i+10]=r
    import warnings; warnings.filterwarnings('ignore'); S[i//10]=np.nanmedian(r.reshape(10,1445,10).transpose(1,0,2).reshape(1445,-1),1)
out.flush(); np.save(f'{B}/join/{flt}_flat2_small.npy',S); print('done',flt)
