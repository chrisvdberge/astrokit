"""Repair missing star centres, wild and dark single pixels; stretch for StarXTerminator (invertible).
-> colour/lin.npy [3,H,W] = F062, F106, (F184+F213 balanced)/2, north up;  colour/st.xisf"""
import json,os,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.ndimage import median_filter,minimum_filter,label,binary_dilation,find_objects,distance_transform_edt,gaussian_filter as G
from xisf import XISF
B=os.environ['ROMAN_WALL']; os.makedirs(B+'/colour',exist_ok=True); FL=('f062','f106','f184','f213'); a=np.stack([np.load(f'{B}/join/{f}_flat.npy')[::-1] for f in FL]); H,W=a.shape[1:]; ker=np.ones((3,3),bool); ker[1,1]=False
med=[median_filter(np.nan_to_num(x),footprint=ker) for x in a]; out=[]
for c,f in enumerate(FL):
    x=a[c].copy(); lo0=np.nanpercentile(x[::7,::7],.02); m=med[c]; oth=[k for k in range(4) if k!=c]
    ex=[(a[k]-med[k]) for k in oth]; e=np.nanmax(np.stack(ex),0); own=x-m; sd=1.48*np.nanmedian(abs(own))
    wild=(own>12*sd)&(own>3*abs(m)+.5)&(own>25*np.maximum(np.nan_to_num(e),sd)); mn=minimum_filter(np.where(np.isfinite(x),x,np.inf),footprint=ker); dark=(x<mn-6*sd)&(x-lo0<.6*(mn-lo0))   # darker than its darkest neighbour
    x[wild|dark]=np.nan; h=np.isnan(x); l,n=label(h); big=0
    w=(~h).astype('f4'); g=G(np.where(h,0,x),1)/np.maximum(G(w,1),1e-3); y=np.where(h,g,x)
    for j,o in enumerate(find_objects(l),1):
        o2=tuple(slice(max(0,q.start-3),q.stop+3) for q in o); s=l[o2]==j; rim=binary_dilation(s,iterations=1)&~h[o2]; r=x[o2][rim]
        if s.sum()<3 or r.size==0 or np.median(r)<20 or np.isnan(a[c][o2][s]).mean()<.5: continue
        d=distance_transform_edt(s); t=np.percentile(r,75); y[o2][s]=(t*(1+.6*d))[s]; big+=1
    print(f,'wild',int(wild.sum()),'dark',int(dark.sum()),'missing',int(np.isnan(a[c]).sum()),'star centres rebuilt',big,flush=True); out.append(y.astype('f4'))
L=(out[2]+out[3]*1.987/1.834)/2   # both filters on the same star brightness, see 08_star_colours.py
S=np.stack([out[0],out[1],L]); np.save(B+'/colour/lin.npy',S)
par=[]; T=[]
for x in S:
    lo=float(np.percentile(x[::7,::7],.02)); k=float(np.percentile(x[::7,::7],60)-lo); lo-=.1*k; top=float(np.arcsinh(4000/k)); par.append((lo,k,top)); T.append(np.clip(np.arcsinh((x-lo)/k)/top,0,1)*.98+.01)
json.dump(par,open(B+'/colour/st.json','w')); print(par); XISF.write(B+'/colour/st.xisf',np.stack(T,-1).astype('f4'))
