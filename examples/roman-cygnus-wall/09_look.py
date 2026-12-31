"""The look: starless nebula in its own balance, stars calibrated apart (typical star white), a scratch patched. Change this one for another look.
Usage: 09_look.py [carina|filter_order|gas_red]  -> final/CygnusWall_<palette>_{full.tif,full.jpg,2400.jpg}"""
import json,os,sys,numpy as np,tifffile
from scipy.ndimage import gaussian_filter as G,median_filter,binary_dilation
from xisf import XISF
from PIL import Image
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../skill/space-telescope')); import palettes
B=os.environ['ROMAN_WALL']; os.makedirs(B+'/final',exist_ok=True); name=sys.argv[1] if len(sys.argv)>1 else 'carina'
W=(.098,1.,1.987)   # typical star in F062, F106 and F184, from 08_star_colours.py
lin=np.load(B+'/colour/lin.npy'); par=json.load(open(B+'/colour/st.json')); sl,nr=(XISF(f'{B}/colour/{n}.xisf').read_image(0).transpose(2,0,1).astype('f4') for n in ('st_sl','sl_nr'))
# a scratch on the detector, bottom right corner: replaced by its smooth surroundings with the same grain
z=np.s_[4660:4850,4690:4830]; bad=np.zeros((190,140),bool); yy,xx=np.mgrid[:190,:140]
for c in range(3): q=nr[c][z]; e=median_filter(q,41)-q; bad|=G(e,1)>3*1.48*np.median(abs(e))
bad=binary_dilation(bad&(abs(xx-(105-(yy-32)*.42))<16),iterations=3)|(abs(xx-(112-(yy-33)*.46))<8)&(yy>15)&(yy<130); print('scratch px',int(bad.sum()))
for c in range(3): q=nr[c][z]; w=(~bad).astype('f4'); f=G(q*w,5)/np.maximum(G(w,5),1e-3); nr[c][z]=np.where(bad,f+np.random.default_rng(c).normal(0,1.48*np.median(abs(q-G(q,2))),q.shape),q)
S=[];N=[]
for c in range(3):   # stars = image minus starless image, both linear; nebula stays stretched
    lo,k,top=par[c]; x=sl[c]; m=median_filter(x,5); d=x-m; x=np.where(abs(d)>6*1.48*np.median(abs(d[::5,::5])),m,x)
    S.append(np.maximum(lin[c]-(np.sinh((x-.01)/.98*top)*k+lo),0)/W[c]); a,b=np.percentile(x[::5,::5],[.3,99.8]); v=np.clip((nr[c]-a)/(b-a),0,1.15); N.append((v+.35*(v-G(v,40))*np.clip(4*v,0,1)).astype('f4'))
S=np.stack(S); L=S.max(0); f=np.clip(np.arcsinh(np.maximum(L-.12,0)/1.2)/np.arcsinh(900/1.2),0,1)
col=S[::-1]/np.maximum(L,1e-6); m=col.mean(0); col=np.clip(m+(col-m)*np.clip(1.15-f,0,1),0,1); col=col/np.maximum(col.max(0),1e-3)   # bright centres go to white
stars=np.clip(col*f**(1/.95)*1.25,0,1)*np.array([1.,.965,.90],'f4')[:,None,None]   # slightly warm
c=np.clip(getattr(palettes,name)(*N),0,1.1)/1.1; y=(c*np.array([.35,.45,.2],'f4')[:,None,None]).sum(0); c=np.clip(y+(c-y)*1.12,0,1); c=.02+.93*(c*c*(3-2*c)*.55+c*.45)
o=1-(1-np.clip(c,0,1))*(1-stars); o=(o.transpose(1,2,0)*65535+.5).astype('u2')[12:-12,12:-12]; d=f'{B}/final/CygnusWall_{name}_'
tifffile.imwrite(d+'full.tif',o,photometric='rgb',compression='zlib'); u=Image.fromarray((o>>8).astype('u1')); u.save(d+'full.jpg',quality=95); u.resize((2400,2400),3).save(d+'2400.jpg',quality=93)
print(o.shape,'white %.3f%% black %.3f%%'%(100*(o.min(2)>65000).mean(),100*(o.max(2)<300).mean()))
