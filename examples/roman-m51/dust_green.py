"""How much green does dust take away, compared with blue? The dust law (Cardelli, Clayton & Mathis 1989) and the M51 data,
in plain filter order and with the blended green. Low = yellow dust, 0.3 to 0.55 = brown dust as in visible light."""
import os
import numpy as np
from scipy.ndimage import gaussian_filter as G,median_filter
def ccm(l,Rv=3.1):
    x=1/l
    if x<1.1: a,b=.574*x**1.61,-.527*x**1.61
    else:
        y=x-1.82; a=np.polyval([.32999,-.77530,.01979,.72085,-.02427,-.50447,.17699,1],y); b=np.polyval([-2.09002,5.30260,-.62251,-5.38434,1.07233,2.28305,1.41338,0],y)
    return a+b/Rv
print('A/Av',{l:round(float(ccm(l)),3) for l in(.45,.53,.55,.60,.64,.62,1.577,2.125)})
th=lambda r,g,b:(ccm(g)-ccm(r))/(ccm(b)-ccm(r))
print('theory: green share, visible BVR .44/.55/.64 %.2f; camera .46/.53/.60 %.2f; Roman straight %.2f; Roman F062/F106/(F158+F213) %.2f'%(th(.64,.55,.44),th(.60,.53,.46),th(2.125,1.577,.62),(ccm(1.06)-.5*(ccm(1.577)+ccm(2.125)))/(ccm(.62)-.5*(ccm(1.577)+ccm(2.125)))))
def meas(I,ok,s1,s2,name):
    L=np.log(np.maximum(np.stack([G(i,s1) for i in I]),1e-9)); w=G(ok.astype('f4'),s2); D=np.stack([l-G(np.where(ok,l,0),s2)/np.maximum(w,1e-3) for l in L]); m=ok&(w>.8)
    x=D[2]-D[0]; y=D[1]-D[0]; t=m&(x<np.percentile(x[m],15))&(D[1]<0)           # the dustiest pixels: redder and darker than around them
    print('%-26s n=%6d  blue vs red %.1f%%  green vs red %.1f%%  green share %.2f'%(name,t.sum(),100*np.expm1(np.median(x[t])),100*np.expm1(np.median(y[t])),np.median(y[t])/np.median(x[t])))
if __name__=='__main__':
    Y=np.load(os.environ['ROMAN_M51']+'/colour/lin_clean.npy')[:,900:1950,1700:2650]; ok=G(Y[1],3)>.3
    st=Y[1]>1.6*median_filter(Y[1],9)+.05; ok&=~(G(st.astype('f4'),1.5)>.05)
    for s1,s2 in((1.5,12),(3,25)):
        meas(Y,ok,s1,s2,'M51 Roman straight'); ir=np.sqrt(np.maximum(Y[0],1e-3)*np.maximum(Y[1],1e-3)); v=np.maximum(Y[2],1e-3); meas(np.stack([ir,ir**.4*v**.6,ir**-.15*v**1.15]),ok,s1,s2,'M51 our palette')
