"""The look of v3 + a small lift of the faint tails. tone() works per pixel; everything that needs neighbours comes in as
smooth fields made on the 4320 px preview, so preview and full size look the same."""
import os
import numpy as np
from scipy.ndimage import gaussian_filter as G
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
B=ROOT+'/colour/'
WG,WB,GAM,A,TOP=.6,1.15,.6,.2,60.; WL=(.25,.45,.30); COOL=np.log(np.array([1.03,1,.95]))[:,None,None]; e=.004
smooth=lambda x,a,b:(lambda t:t*t*(3-2*t))(np.clip(np.log(np.maximum(x,1e-5)/a)/np.log(b/a),0,1))
KC=.1   # below this signal the colour comes from the smooth preview colour
def base(Y,keep,cs,tail):
    """brightness curve f and colour index c; cs = smooth colour used where the signal is weak"""
    F=np.log(np.maximum(Y,0)+e); c=F[2]-.5*(F[0]+F[1]); I=np.maximum(Y.mean(0),0); k=I/(I+KC); c=cs+(c-cs)*k
    lum=.5*(Y[0]+Y[1])*np.exp(np.clip(keep*c*(WG*WL[1]+WB*WL[2]),-2,2))+tail
    return np.clip(np.arcsinh(np.maximum(lum,0)/A)/np.arcsinh(TOP/A),0,1),c
def fields(Y,g,lift):
    I=G(np.maximum(Y.mean(0),0),1.5); keep=I/(I+.03); Ys=np.stack([G(np.maximum(y,0),1.5) for y in Y]); F=np.log(Ys+e); cs=F[2]-.5*(F[0]+F[1])
    tail=lift*np.maximum(g,0)*smooth(g,.004,.03)*(1-smooth(g,.1,.6)); f,_=base(Y,keep,cs,tail)
    D=G(np.clip((np.arcsinh(np.maximum(g,0)/.05)/np.arcsinh(60/.05)-.2)/.2,0,1),8); return dict(keep=keep,cs=cs,tail=tail,D=D,f12=G(f,12),f45=G(f,45))
def tone(Y,V,P):
    f,c=base(Y,P['keep'],P['cs'],P['tail'])
    f=np.clip(f+P['D']*(.35*np.clip(f-P['f12'],-.12,.12)+.4*np.clip(f-P['f45'],-.15,.15))*np.sqrt(1-f),0,1)
    L=(np.stack([0*c,WG*c,WB*c])+COOL)*P['keep']; o=np.exp(np.clip(L*GAM,-3,3)); o/=(o*np.array([.3,.59,.11])[:,None,None]).sum(0); o=f*o; mx=o.max(0)
    k=np.where(mx>1,(1-f)/np.maximum(mx-f,1e-6),1); o=f+(o-f)*np.clip(k,0,1); return (.03+.97*np.clip(o,0,1))*np.clip(V,0,1)
