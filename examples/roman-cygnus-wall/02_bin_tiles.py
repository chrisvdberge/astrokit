"""Bin finished L3 coadd tiles 4x4 (0.055 -> 0.22 arcsec/px), plain mean of valid pixels so stars keep their flux.
Also stores, per contributing exposure+detector, its share of every binned pixel (share) and the sky level the
pipeline subtracted for it in this tile (level), so the per-tile sky matching can be undone.  Usage: 02_bin_tiles.py f062 ..."""
import sys,os,glob,re,warnings
import numpy as np, asdf
warnings.filterwarnings('ignore')
B=os.environ['ROMAN_WALL']; O=os.path.join(B,'bin4'); os.makedirs(O,exist_ok=True)
b=lambda x:x.reshape(1250,4,1250,4).sum((1,3))
for flt in sys.argv[1:]:
    for f in sorted(glob.glob(f'{B}/coadd_L3/*_{flt}_coadd.asdf')):
        g=re.search(r'_v\d+(\d{3})_(\d+[pm]\d+x\d+y\d+)_',f); k=g[2]+'_'+g[1]; o=f'{O}/{flt}_{k}.npz'
        if os.path.exists(o): continue
        with asdf.open(f) as a:
            r=a['roman']; m=r['meta']; w=m['wcsinfo']
            d=np.array(r['data'],'f4'); wt=np.array(r['weight'],'f4'); e=np.array(r['err'],'f4'); c=np.array(r['context'])
            mem=[re.search(r'_(\d{4})_(wfi\d+)',x) for x in m['resample']['members']]; mem=[x[1]+x[2] for x in mem]
            lev=np.array([0. if x is None else float(x) for x in m['individual_image_meta']['background']['level']])
            wcs=dict(x_ref=w['x_ref'],y_ref=w['y_ref'],ra_ref=w['ra_ref'],dec_ref=w['dec_ref'],scale=w['pixel_scale_ref'])
        assert len(mem)==len(lev),k
        ok=np.isfinite(d)&(wt>0)&np.isfinite(e); n=b(ok.astype('f4'))
        bit=lambda i:(c[i//32]>>np.uint32(i%32))&1
        nb=sum(bit(i).astype('f4') for i in range(len(mem)))
        with np.errstate(all='ignore'):
            q=b(np.where(ok,d,0))/n; s=np.sqrt(b(np.where(ok,e*e,0)))/n
            sh=np.stack([np.nan_to_num(b(np.where(ok&(nb>0),bit(i)/nb,0))/n) for i in range(len(mem))])
        neg=int((np.isfinite(d)&(wt<0)).sum()); emp=int((~np.isfinite(d)).sum()); wb=b(np.where(ok,wt,0))/16
        q[n<8]=np.nan
        np.savez(o,data=q.astype('f4'),err=s.astype('f4'),weight=wb.astype('f4'),share=sh.astype('f2'),level=lev,members=np.array(mem),**wcs)
        print(flt,k,'median %.4f valid %.4f members %d neg-weight px %d'%(np.nanmedian(q) if np.isfinite(q).any() else np.nan,np.isfinite(q).mean(),len(mem),neg),flush=True)
