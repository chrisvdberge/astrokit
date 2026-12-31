"""Star removal and noise reduction in a separate PixInsight instance (needs StarXTerminator and NoiseXTerminator). PIXINSIGHT = path of the program.
  split    colour/st.xisf -> colour/st_sl.xisf (starless)
  denoise  loose pixels out, a second star pass against leftover spikes, noise reduction, nebula only -> colour/sl_nr.xisf
Other tools work too: they only have to turn st.xisf into an image of the same size without stars."""
import json,os,subprocess,sys,numpy as np
from scipy.ndimage import median_filter
from xisf import XISF
D=os.environ['ROMAN_WALL']+'/colour/'; PI=os.environ.get('PIXINSIGHT','/Applications/PixInsight/PixInsight.app/Contents/MacOS/PixInsight')
SXT="var X=new StarXTerminator; X.output_stars=false; X.unscreen=false; X.overlap=0.5; ex(X,'StarXTerminator');\n"
NXT="var N=new NoiseXTerminator; N.enable_color_separation=true; N.enable_frequency_separation=false; N.denoise_intensity=0.6; N.denoise_color=0.8; N.iterations=2; N.detail=0.2; N.overlap=0.5; ex(N,'NoiseXTerminator');\n"
def run(a,b,steps):
    st=D+'pixinsight.txt'; js=D+'pixinsight.js'
    if os.path.exists(st): os.remove(st)
    open(js,'w').write('#engine v8\nvar st=%s; try { var W=ImageWindow.open(%s)[0]; function ex(p,n){ if(!p.executeOn(W.mainView)) throw new Error(n+" failed"); }\n%sif(!W.saveAs(%s,false,false,false,false)) throw new Error("could not save"); W.forceClose(); File.writeTextFile(st,"DONE"); } catch(e) { File.writeTextFile(st,"ERROR "+e); }\n'%(json.dumps(st),json.dumps(D+a),steps,json.dumps(D+b)))
    with open(D+'pixinsight.out','w') as o: subprocess.run([PI,'-n','--automation-mode','--no-startup-check-updates','--no-splash','-r='+js,'--force-exit'],stdout=o,stderr=subprocess.STDOUT)
    r=open(st).read() if os.path.exists(st) else 'no answer, see '+D+'pixinsight.out'
    if r!='DONE': sys.exit('PixInsight: '+r)
    print(b,'ready')
if sys.argv[1]=='split': run('st.xisf','st_sl.xisf',SXT)
else:
    x=XISF(D+'st_sl.xisf').read_image(0).astype('f4')
    for c in range(3): m=median_filter(x[...,c],5); d=x[...,c]-m; b=abs(d)>6*1.48*np.median(abs(d[::5,::5])); x[...,c]=np.where(b,m,x[...,c]); print('loose pixels',int(b.sum()))
    XISF.write(D+'sl_in.xisf',x); run('sl_in.xisf','sl_nr.xisf',SXT+NXT)
