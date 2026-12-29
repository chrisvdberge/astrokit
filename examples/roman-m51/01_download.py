"""Resumable download of the Roman M51 L3 coadds (program 1089, 2026-12-16) via astroquery."""
import csv,os,re,sys,time,threading
from concurrent.futures import ThreadPoolExecutor
from astroquery.mast import MastMissions
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ['ROMAN_M51']   # ROMAN_M51 = the folder for the data (needs about 140 GB)
H=HERE; D=os.path.join(ROOT,'coadd_L3'); os.makedirs(D,exist_ok=True)
rows=list(csv.DictReader(open(os.path.join(H,'coadds.csv'))))
def xy(r): return tuple(map(int,re.search(r'x(\d+)y(\d+)_f',r['filename']).groups()))
FO={'f158':0,'f062':1,'f213':2}
rows.sort(key=lambda r:(FO[r['filename'][-15:-11]],(xy(r)[0]-50)**2+(xy(r)[1]-70.5)**2, xy(r), r['filename']))
loc=threading.local(); bad=0; done=0; t0=time.time(); got=0; lock=threading.Lock()
def get(r):
    global bad,done,got
    f=os.path.join(D,r['filename']); n=int(r['size'])
    if not (os.path.exists(f) and os.path.getsize(f)==n):
        if not hasattr(loc,'m'): loc.m=MastMissions(mission='roman')
        for a in range(6):
            if bad>=6: return
            try:
                p=f+'.part'
                if os.path.exists(p): os.remove(p)
                s=loc.m.download_file(r['uri'],local_path=p,verbose=False)
                if os.path.exists(p) and os.path.getsize(p)==n:
                    os.replace(p,f)
                    with lock: bad=0; got+=n
                    break
                raise RuntimeError(str(s)[:200])
            except Exception as e:
                with lock: bad+=('403' in str(e) or '429' in str(e))  # refusals stop the run, dropped connections only retry
                print('retry',r['filename'],str(e)[:200],flush=True); time.sleep(20*(a+1))
        else: print('FAILED',r['filename'],flush=True); return
    with lock:
        done+=1; print(f"{done}/{len(rows)} {r['filename']} {got/1e9:.1f} GB {got/1e6/(time.time()-t0):.1f} MB/s",flush=True)
with ThreadPoolExecutor(3) as ex: list(ex.map(get,rows))
print('END ok',done,'of',len(rows),'stopped early' if bad>=6 else '')
