"""Run PixInsight in its own separate instance with generated scripts. An open PixInsight is not touched.
Filter, sensor and white-reference curves are read from the user's own PixInsight installation."""
import json, re, subprocess, sys
from pathlib import Path
import cv2, numpy as np
from . import xisf
from .config import ConfigError

DEF = {"darwin": ("/Applications/PixInsight/PixInsight.app/Contents/MacOS/PixInsight", "/Applications/PixInsight/library", "/Applications/PixInsight/src/scripts"),
       "linux": ("/opt/PixInsight/bin/PixInsight", "/opt/PixInsight/library", "/opt/PixInsight/src/scripts"),
       "win32": ("C:/Program Files/PixInsight/bin/PixInsight.exe", "C:/Program Files/PixInsight/library", "C:/Program Files/PixInsight/src/scripts")}


def place(P, key):
    v = Path(P.pi(key) or DEF.get(sys.platform, DEF["linux"])[["app", "library", "scripts"].index(key)])
    if not v.exists():
        raise ConfigError(f"PixInsight {key} not found at {v}; set it in [pixinsight]")
    return v


def run(P, name, body, log):
    """body: PJSR code that may call w("text") to report. Returns the reported lines."""
    st, js = P.w(f"{name}.txt"), P.w(f"{name}.js")
    st.unlink(missing_ok=True)
    pre, _, main = body.rpartition("//MAIN\n")
    js.write_text("#engine v8\n" + pre + f"var out=''; function w(s){{ out+=s+'\\n'; File.writeTextFile({json.dumps(str(st))},out); }}\n"
                  "function sv(W,f){ if(!W.saveAs(f,false,false,false,false)) throw new Error('could not save '+f); }\n"
                  "function op(f){ var a=ImageWindow.open(f); if(!a.length) throw new Error('could not open '+f); return a[0]; }\n"
                  "function ex(p,W,n){ if(!p.executeOn(W.mainView)) throw new Error(n+' failed'); w(n+' ok'); }\n"
                  "try {\n" + main + "\nw('DONE');\n} catch(x) { w('ERROR '+x+' '+(x.stack||'')); }\n")
    log(f"PixInsight: {name} ...")
    with open(P.w(f"{name}.out"), "w") as fh:
        try:
            subprocess.run([str(place(P, "app")), "-n", "--automation-mode", "--no-startup-check-updates", "--no-splash", f"-r={js}", "--force-exit"],
                           stdout=fh, stderr=subprocess.STDOUT, timeout=P.pi("timeout", 7200))
        except subprocess.TimeoutExpired:
            raise RuntimeError(f"PixInsight {name}: stopped after the time limit; see {st}")
    txt = st.read_text() if st.exists() else ""
    for l in txt.splitlines():
        log("   " + l)
    if not txt.rstrip().endswith("DONE"):
        raise RuntimeError(f"PixInsight {name} did not finish; see {st} and {P.w(name + '.out')}")
    return txt.splitlines()


def curves(P, file="filters.xspd"):
    t = (place(P, "library") / file).read_text(errors="replace")
    out = {}
    for tag in re.findall(r"<\w+\s[^>]*\bdata=\"[^>]*>", t):
        d = dict(re.findall(r'(\w+)="([^"]*)"', tag))
        if "name" in d:
            out[d["name"]] = d["data"]
    return out


def curve(P, name, file="filters.xspd"):
    c = curves(P, file)
    if name not in c:
        word = name.split()[0].lower()
        near = [k for k in c if word in k.lower()][:12]
        raise ConfigError(f"no curve called {name!r} in {file}. Similar: {near or 'none'}; see 'astrokit curves <text>'")
    return c[name]


def _dbs(P, key):
    pat = P.pi(key)
    if not pat:
        raise ConfigError(f"set [pixinsight] {key} to the Gaia files, e.g. \"/data/gdr3/*.xpsd\"")
    p = Path(pat)
    fs = sorted(str(f) for f in p.parent.glob(p.name) if not f.name.startswith("._"))
    if not fs:
        raise ConfigError(f"no Gaia files match {pat}")
    return [[f] for f in fs]


def source(P):
    f = P.work / "mosaic_clean.npy"
    return np.load(f if f.exists() else P.need("mosaic.npy", "combine"))


def _roi(P, rgb):
    """Darkest 200 px patch with few stars. In a dark-nebula field, set [spcc] roi by hand."""
    M = np.load(P.w("starmask.npy")).astype("f4")
    a = np.where(M > 0, np.nan, rgb.mean(0))
    H, W = M.shape
    best = None
    for y in range(200, H - 400, 100):
        for x in range(200, W - 400, 100):
            z = a[y:y + 200, x:x + 200]
            if np.isnan(z).mean() < 0.35:
                v = np.nanmean(z)
                if best is None or v < best[0]:
                    best = (v, x, y)
    if best is None:
        raise ConfigError("no clean sky found; set [spcc] roi = [x0, y0, x1, y1]")
    return [best[1], best[2], best[1] + 200, best[2] + 200]


def spcc(P, log):
    if "L" in P.chans:
        xisf.write(P.w("L.xisf"), source(P)[0].clip(0, 1))  # also the start for other tools than rc
    if "R" not in P.chans:
        return log("no colour channels: SPCC skipped")
    from .mosaic import Canvas
    a = source(P)[-3:].clip(0, 1)
    cv = Canvas(P)
    xisf.write(P.w("RGB.xisf"), a)
    roi = P.get("spcc", "roi") or _roi(P, a)
    names = {k: P.get("spcc", k) for k in ("red", "green", "blue", "qe")}
    if None in names.values():
        raise ConfigError("[spcc] needs red, green, blue and qe (names as in PixInsight; 'astrokit curves <text>' searches them)")
    white = P.get("spcc", "white", "Average Spiral Galaxy")
    ra, dec = cv.sky(cv.W / 2, cv.H / 2)
    px = P.get("optics", "pixel")
    fl = 206.264806 * px / P.scale
    jd = (P.get("target", "epoch", 2016.0) - 2000) * 365.25 + 2451545.0
    J = json.dumps
    log(f"SPCC: {names}, white {white}, background area {roi}")
    q = "".join(f"P.{c}FilterTrCurve={J(curve(P, names[c]))}; P.{c}FilterName={J(names[c])};\n" for c in ("red", "green", "blue"))
    run(P, "spcc", f"""#define USE_SOLVER_LIBRARY true
#define SETTINGS_MODULE "SOLVER"
#define STAR_CSV_FILE   File.systemTempDirectory + "/stars.csv"
#include "{(place(P, 'scripts') / 'ImageSolver/ImageSolver.js').as_posix()}"
//MAIN
for (var a of [[Gaia.DataRelease_3,{J(_dbs(P, 'gaia_dr3'))}],[Gaia.DataRelease_3_SP,{J(_dbs(P, 'gaia_dr3sp'))}]]) {{
  var G=new Gaia; G.command="configure"; G.dataRelease=a[0]; G.databaseFilePaths=a[1]; G.executeGlobal(); }}
var W=op({J(str(P.w('RGB.xisf')))});
var s=new ImageSolver(); s.interactive=false; s.initialize(W,false);
var M=s.metadata; M.ra={float(ra)}; M.dec={float(dec)}; M.focal={fl}; M.useFocal=true; M.xpixsz={px};
M.resolution=M.xpixsz/M.focal*0.18/Math.PI; M.referenceSystem="ICRS"; M.topocentric=false; M.observationTime=M.startTime={jd};
var C=s.solverCfg; C.catalogMode=CatalogMode.Automatic; C.autoMagnitude=true; C.distortionCorrection=true; C.showStars=false; C.generateErrorImg=false; C.projection=0;
s.solveImage(W); if(!W.hasAstrometricSolution) throw new Error("plate solving failed");
w("solved, focal "+s.metadata.focal+" ra "+s.metadata.ra+" dec "+s.metadata.dec);
var P=new SpectrophotometricColorCalibration;
P.applyCalibration=true; P.narrowbandMode=false; P.whiteReferenceSpectrum={J(curve(P, white, 'white-references.xspd'))}; P.whiteReferenceName={J(white)};
{q}P.deviceQECurve={J(curve(P, names['qe']))}; P.deviceQECurveName={J(names['qe'])};
P.catalogId="GaiaDR3SP"; P.autoLimitMagnitude=true; P.neutralizeBackground=true; P.backgroundReferenceViewId=""; P.backgroundLow=-2.8; P.backgroundHigh=2.0;
P.backgroundUseROI=true; P.backgroundROIX0={roi[0]}; P.backgroundROIY0={roi[1]}; P.backgroundROIX1={roi[2]}; P.backgroundROIY1={roi[3]};
P.generateGraphs=false; P.generateStarMaps=false; P.generateTextFiles=false;
ex(P,W,"SPCC"); sv(W,{J(str(P.w('RGB_spcc.xisf')))});
""", log)


RC = {"L": dict(sharpen_stars=0.30, sharpen_nonstellar=0.45, denoise=0.60, denoise_color=None),
      "RGB": dict(sharpen_stars=0.30, sharpen_nonstellar=0.25, denoise=0.70, denoise_color=0.95)}


def rc(P, log):
    """BlurXTerminator, StarXTerminator, NoiseXTerminator on L and on RGB."""
    jobs = []
    if "L" in P.chans:
        xisf.write(P.w("L.xisf"), source(P)[0].clip(0, 1))
        jobs.append(("L", P.w("L.xisf")))
    if "R" in P.chans:
        jobs.append(("RGB", P.need("RGB_spcc.xisf", "spcc")))
    J, body = json.dumps, "//MAIN\n"
    for n, f in jobs:
        o = {**RC[n], **P.get("rc", n, {})}
        if n == "RGB" and "L" not in P.chans and "RGB" not in P.raw.get("rc", {}):
            o["sharpen_nonstellar"] = 0.45  # colour also carries the detail
        if set(o) != set(RC[n]):
            raise ConfigError(f"[rc] {n}: allowed settings are {', '.join(RC[n])}")
        log(f"{n}: {o}")
        color = n == "RGB"
        t = lambda k: J(str(P.w(f"{n}_{k}.xisf")))
        body += f"""var W=op({J(str(f))});
var B=new BlurXTerminator; B.correct_only=false; B.sharpen_stars={o['sharpen_stars']}; B.adjust_star_halos=0; B.auto_nonstellar_psf=true; B.sharpen_nonstellar={o['sharpen_nonstellar']}; B.lunar_planetary=false; B.overlap=0.5;
ex(B,W,"{n} BXT"); sv(W,{t('bxt')});
var ids=ImageWindow.windows.map(x=>x.mainView.id); var X=new StarXTerminator; X.output_stars=true; X.unscreen=false; X.overlap=0.5; ex(X,W,"{n} SXT"); sv(W,{t('sl')});
var ns=0; for (var x of ImageWindow.windows) if (ids.indexOf(x.mainView.id)<0) {{ sv(x,{t('stars')}); ns++; }} if(ns!=1) throw new Error("star image missing");
var N=new NoiseXTerminator; N.enable_color_separation={J(color)}; N.enable_frequency_separation=false; N.denoise_intensity={o['denoise']}; {f"N.denoise_color={o['denoise_color']};" if color else ""} N.iterations=2; N.detail=0.20; N.overlap=0.5;
ex(N,W,"{n} NXT"); sv(W,{t('nxt')});
for (var x of ImageWindow.windows) x.forceClose();
"""
    run(P, "rc", body, log)
