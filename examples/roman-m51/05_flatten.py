"""Full 0.22"/px canvas: undo pipeline sky matching, subtract one offset per detector + a degree-2 surface.
Usage: 05_flatten.py f158 -> join/<flt>_flat.npy (row 0 = south; sky = 0; MJy/sr)"""
import sys,os,glob,re
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
B=ROOT; flt=sys.argv[1]; M=np.load(f'{B}/join/model_{flt}.npz'); off=dict(zip(M['det'].tolist(),M['off']))
H,W=16850,14450; sm=np.zeros((H,W),'f4'); ct=np.zeros((H,W),'u1')
for f in glob.glob(f'{B}/bin4/{flt}_202p46x*.npz'):
    x,y=map(int,re.search(r'x(\d+)y(\d+)\.npz',f).groups()); t=np.load(f)
    s=np.array([l-off[str(m)[4:]] for m,l in zip(t['members'],t['level'])],'f4'); d=t['data']+np.tensordot(s,t['share'].astype('f4'),1)
    v=np.s_[(y-63)*1200:(y-63)*1200+1250,(x-44)*1200:(x-44)*1200+1250]; g=np.isfinite(d); sm[v]+=np.where(g,d,0); ct[v]+=g
X=((np.arange(W)+.5)/10-.5)/(W/10)*2-1; c=M['poly']; n=2
for i in range(H):
    Y=((i+.5)/10-.5)/(H/10)*2-1; k=0; p=0
    for a in range(n+1):
        for b in range(n+1-a): p=p+c[k]*X**a*Y**b; k+=1
    with np.errstate(all='ignore'): sm[i]=sm[i]/ct[i]-p
np.save(f'{B}/join/{flt}_flat.npy',sm)
