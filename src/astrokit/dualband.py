"""Dual-band (LP / duo filter) colour data: split H-alpha and OIII, one shared stretch, palette, stars.
Input is the linear stack in raw sensor colour, sharpened and with the stars taken out. No SPCC before this."""
import argparse, json, sys, tomllib
from pathlib import Path
import cv2, numpy as np
from . import pi, xisf
from .config import MACHINE, ConfigError

# Rows: H-alpha, OIII from R, G, B in raw sensor colour. Measured from the output of the DBXtract script (IMX462 preset).
SENSORS = {"imx462": ((1.244, -0.079, -0.014), (-0.160, 1.272, 0.226))}


def sky(a):
    """Level and noise of the darker sky, ignoring empty borders."""
    v = a[a != 0]
    if v.size < 1000:
        raise ValueError("the image is empty")
    d = np.diff(a, axis=-1)
    n = 1.4826 * np.median(np.abs(d[d != 0])) / 2 ** 0.5
    return float(np.percentile(v, 25)), float(max(n, 1e-9))


def split(rgb, coef):
    if rgb.shape[0] != 3:
        raise ValueError("split needs a colour image")
    empty = (rgb == 0).all(0)
    out = np.tensordot(np.asarray(coef, "f4"), rgb, 1)
    out[:, empty] = 0
    return out


def tilt(ha, o, block=48):
    """Slope of OIII that H-alpha does not have: plane fitted to OIII - k * Ha - c. Returns (plane, peak size, k).
    The halo of a bright star upsets this: remove the halo first."""
    h, w = ha.shape
    f = lambda a: cv2.resize(a, (w // block, h // block), interpolation=cv2.INTER_AREA).astype("f8")
    A, O = f(ha), f(o)
    y, x = np.mgrid[:A.shape[0], :A.shape[1]]
    X, Y = (x + .5) / A.shape[1] - .5, (y + .5) / A.shape[0] - .5
    m = f((ha != 0).astype("f4")) > 0.999
    m &= A < np.percentile(A[m], 60)                       # the faint part only
    M = np.stack([np.ones_like(X), A, X, Y], -1)
    for _ in range(5):
        p = np.linalg.lstsq(M[m], O[m], rcond=None)[0]
        r = O - M @ p
        m &= np.abs(r) < 3 * 1.4826 * np.median(np.abs(r[m])) + 1e-12
    yy, xx = np.mgrid[:h, :w].astype("f4")
    pl = p[2] * ((xx + .5) / w - .5) + p[3] * ((yy + .5) / h - .5)
    return pl.astype("f4"), float((abs(p[2]) + abs(p[3])) / 2), float(p[1])


def stretch(ha, o, target=0.16, depth=0.07):
    """The same curve for both. Only the sky level of OIII is moved, by adding a constant.
    The black point follows the brightness of the nebula, not the noise: otherwise denoised data gets a harder stretch."""
    (sh, nh), (so, no) = sky(ha), sky(o)
    o = np.where(o != 0, o + (sh - so), 0)
    g = cv2.GaussianBlur(ha, (0, 0), 4)
    black = sh - max(depth * (np.percentile(g[ha != 0], 99) - sh), nh, no)
    if black >= sh:
        raise ValueError("no noise found; is this image linear?")
    t = (sh - black) / (1 - black)
    m = t * (target - 1) / (2 * t * target - target - t)   # midtone that puts the sky at target
    f = lambda a: np.where(a != 0, mtf(np.clip((a - black) / (1 - black), 0, 1), m), 0).astype("f4")
    return f(ha), f(o)


def mtf(x, m):
    return (m - 1) * x / ((2 * m - 1) * x - m)


def palette(h, o, name):
    if name == "hoo":
        return np.stack([h, o, o])
    if name == "foraxx":                                    # green follows whichever is stronger where both are present
        p = h * o
        k = np.power(np.maximum(p, 1e-9), 1 - p)
        return np.stack([h, k * h + (1 - k) * o, o])
    raise ValueError(f"unknown palette {name}")


def star_ratios(s):
    """Median R/G and B/G of the unsaturated stars."""
    g = cv2.GaussianBlur(s[1], (0, 0), 1.5)
    top = (g == cv2.dilate(g, np.ones((9, 9)))) & (g > np.percentile(g, 99))
    y, x = np.nonzero(top)
    f = np.stack([cv2.boxFilter(c, -1, (9, 9), normalize=False)[y, x] for c in s])
    pk = cv2.dilate(s.max(0), np.ones((9, 9)))[y, x]
    ok = (pk < 0.6 * s.max()) & (f.min(0) > 0)
    ok &= f[1] > np.percentile(f[1][ok], 30)
    if ok.sum() < 30:
        raise ValueError(f"only {int(ok.sum())} usable stars found in the star image")
    f = f[:, ok]
    return float(np.median(f[0] / f[1])), float(np.median(f[2] / f[1])), int(ok.sum())


def stars(s, beta=2000.0, blue=0.5):
    """White balance on the average star, one colour per star, asinh stretch without highlight protection."""
    s = np.clip(s, 0, None)
    rg, bg, n = star_ratios(s)
    w = s * np.array([1.03 / rg, 1, 0.97 / bg], "f4")[:, None, None]
    c = np.stack([cv2.GaussianBlur(x, (0, 0), 4) for x in w])
    c[2] *= np.clip(c[1] / np.maximum(c[0], 1e-6), 0.6, 1.6) ** blue
    L = w.mean(0)
    X = L * c / np.maximum(c.mean(0), 1e-6)
    l = np.maximum(X.mean(0), 1e-9)
    return np.clip(X * np.arcsinh(beta * l) / (np.arcsinh(beta) * l), 0, 1), rg, bg, n


def screen(a, b):
    return 1 - (1 - a) * (1 - b)


def curves(y, black=0.0, saturation=1.0):
    """Darker sky and stronger colour for the starless image. Taste, not measurement."""
    y = np.clip((y - black) / (1 - black), 0, 1)
    m = y.mean(0)
    return np.clip(m + (y - m) * saturation, 0, 1)


class _Pix:
    """What pi.run needs: a work folder and the machine settings."""
    def __init__(s, out):
        s.out = out.resolve()
        s.out.mkdir(parents=True, exist_ok=True)
        s.cfg = tomllib.loads(MACHINE.read_text()).get("pixinsight", {}) if MACHINE.exists() else {}

    def w(s, n):
        return s.out / n

    def pi(s, k, d=None):
        return s.cfg.get(k, d)


def _js(p):
    return json.dumps(str(Path(p).resolve()))


def prepare(stack, out, stars=0.0, nonstellar=0.6, mld=0.0, crop=None):
    """BlurX and StarX on the linear stack. Star sharpening is off: sharpened stars turn into discs after the stretch.
    MLDenoise, if used, goes in between: it needs linear data with the stars still in."""
    P = _Pix(out)
    ml = cut = ""
    if crop:
        x, y, w, h = crop
        cut = f"""var a=W.mainView.image; if({x}+{w}>a.width||{y}+{h}>a.height) throw new Error("the crop is larger than the image");
var C=new Crop; C.mode=Crop.AbsolutePixels; C.leftMargin=-{x}; C.topMargin=-{y}; C.rightMargin={x + w}-a.width; C.bottomMargin={y + h}-a.height; ex(C,W,"crop");
"""
    if mld:
        m = P.pi("mldenoise_model")
        if not m or not Path(m).is_file():
            raise ConfigError(f"set [pixinsight] mldenoise_model to the .xmlm file you downloaded from PixInsight, in {MACHINE}")
        ml = f"""sv(W,{_js(P.w('bxt.xisf'))}); var M=new MLDenoise; M.modelPath={_js(m)}; M.amount={mld}; M.overlapPercent=25; M.backend=MLDenoise.Backend_Auto;
M.precision=MLDenoise.Precision_Fast; M.mask=false; M.useCache=false; ex(M,W,"MLDenoise"); sv(W,{_js(P.w('mld.xisf'))});
"""
    pi.run(P, "prepare", f"""//MAIN
var W=op({_js(stack)}); if(W.mainView.image.numberOfChannels<3) throw new Error("this is not a colour image: debayer or stack first");
{cut}var im=W.mainView.image, z=0; for (var i=0;i<100;i++) for (var j=0;j<100;j++) if (im.sample(Math.floor((i+.5)*im.width/100),Math.floor((j+.5)*im.height/100),1)==0) z++;
if (z>20) throw new Error("about "+z/100+" % of the image is empty border. Crop it first (--crop X Y WIDTH HEIGHT): BlurX and StarX go wrong next to it");
var B=new BlurXTerminator; B.correct_only=false; B.sharpen_stars={stars}; B.adjust_star_halos=0; B.auto_nonstellar_psf=true; B.sharpen_nonstellar={nonstellar}; B.lunar_planetary=false; B.overlap=0.5; ex(B,W,"BXT");
{ml}var ids=ImageWindow.windows.map(x=>x.mainView.id); var X=new StarXTerminator; X.output_stars=true; X.unscreen=false; X.overlap=0.5; ex(X,W,"SXT"); sv(W,{_js(P.w('starless.xisf'))});
var n=0; for (var x of ImageWindow.windows) if (ids.indexOf(x.mainView.id)<0) {{ sv(x,{_js(P.w('stars.xisf'))}); n++; }} if(n!=1) throw new Error("star image missing");
""", print)
    if mld:
        k = grain_left(xisf.read(P.w("bxt.xisf")), xisf.read(P.w("mld.xisf")))
        bad = float((k > (1 + np.median(k)) / 2).mean())
        print(f"MLDenoise: {100 * np.median(k):.0f} % of the fine grain left; {100 * bad:.1f} % of the image hardly treated")
        if bad > 0.01:
            print("WARNING: MLDenoise may have skipped blocks. Compare bxt.xisf with mld.xisf, or use NoiseX after the stretch instead.")


def grain_left(a, b, n=100):
    """Fine grain after / before, per block of n pixels. 1 = untouched."""
    out = []
    for x, y in zip(a, b):
        h, w = (d // n * n for d in x.shape)
        f = lambda c: np.median(np.abs((c - cv2.GaussianBlur(c, (0, 0), 1))[:h, :w].reshape(h // n, n, w // n, n).swapaxes(1, 2).reshape(h // n, w // n, -1)), -1)
        p, q = f(x), f(y)
        out.append(np.where(p > 0, q / np.maximum(p, 1e-12), np.nan))
    m = np.nanmean(out, 0)
    return m[np.isfinite(m)]


def denoise(files, out, amount=0.6):
    P = _Pix(out)
    body = "".join(f"""var W=op({_js(f)}); var N=new NoiseXTerminator; N.enable_color_separation=false; N.enable_frequency_separation=false;
N.denoise_intensity={amount}; N.iterations=2; N.detail=0.20; N.overlap=0.5; ex(N,W,"NXT"); sv(W,{_js(P.w(Path(f).stem + '_nxt.xisf'))}); W.forceClose();
""" for f in files)
    pi.run(P, "denoise", "//MAIN\n" + body, print)


def _mono(f):
    a = xisf.read(f)
    if a.shape[0] != 1:
        raise ValueError(f"{f}: expected a mono image")
    return a[0]


def _save(out, name, a, force, png=False):
    f = out / f"{name}.xisf"
    if f.exists() and not force:
        raise ValueError(f"{f} exists; use --force or another --out")
    out.mkdir(parents=True, exist_ok=True)
    xisf.write(f, a)
    if png:
        b = np.clip(a, 0, 1)
        cv2.imwrite(str(out / f"{name}.png"), (b[::-1].transpose(1, 2, 0) * 255 + .5).astype("u1"))
    print(f"wrote {f}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="astrokit-dualband", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("prepare", help="PixInsight: BlurX and StarX on the linear stack -> starless.xisf and stars.xisf")
    q.add_argument("stack")
    q.add_argument("--sharpen-stars", type=float, default=0.0)
    q.add_argument("--sharpen-nonstellar", type=float, default=0.6)
    q.add_argument("--crop", type=int, nargs=4, metavar=("X", "Y", "W", "H"))
    q.add_argument("--mldenoise", type=float, default=0.0, metavar="AMOUNT", help="also run MLDenoise, between BlurX and StarX, e.g. 0.6; then skip 'denoise'")
    a = sub.add_parser("split", help="linear starless image -> Ha.xisf and OIII.xisf")
    a.add_argument("starless")
    a.add_argument("--sensor", choices=SENSORS, default="imx462")
    a.add_argument("--coef", type=float, nargs=6, metavar="N", help="own numbers: Ha from R G B, then OIII from R G B")
    a.add_argument("--remove-tilt", action="store_true", help="subtract the slope that only OIII has (after a mosaic join)")
    b = sub.add_parser("stretch", help="same stretch for both -> Ha_st.xisf and OIII_st.xisf")
    b.add_argument("ha"), b.add_argument("oiii")
    b.add_argument("--sky", type=float, default=0.16)
    n = sub.add_parser("denoise", help="PixInsight: NoiseX on the stretched pair -> *_nxt.xisf")
    n.add_argument("ha"), n.add_argument("oiii")
    n.add_argument("--amount", type=float, default=0.6)
    c = sub.add_parser("finish", help="palette and stars -> one colour image")
    c.add_argument("ha"), c.add_argument("oiii")
    c.add_argument("--palette", choices=["foraxx", "hoo"], default="foraxx")
    c.add_argument("--stars", help="linear star image in raw sensor colour")
    c.add_argument("--star-brightness", type=float, default=2000)
    c.add_argument("--black", type=float, default=0.0, help="darkens the sky, e.g. 0.08")
    c.add_argument("--saturation", type=float, default=1.0)
    for p in (q, a, b, n, c):
        p.add_argument("--out", type=Path, default=Path("dualband"))
        p.add_argument("--force", action="store_true", help="overwrite")
    o = ap.parse_args(argv)
    try:
        made = {"prepare": ["starless", "stars"], "denoise": [Path(getattr(o, k, "")).stem + "_nxt" for k in ("ha", "oiii")]}.get(o.cmd, [])
        for f in made:
            if (o.out / f"{f}.xisf").exists() and not o.force:
                raise ValueError(f"{o.out / f}.xisf exists; use --force or another --out")
        if o.cmd == "prepare":
            prepare(o.stack, o.out, o.sharpen_stars, o.sharpen_nonstellar, o.mldenoise, o.crop)
        elif o.cmd == "denoise":
            denoise([o.ha, o.oiii], o.out, o.amount)
        elif o.cmd == "split":
            coef = np.reshape(o.coef, (2, 3)) if o.coef else SENSORS[o.sensor]
            h, x = split(xisf.read(o.starless), coef)
            pl, size, k = tilt(h, x)
            n = sky(x)[1]
            hs, xs = h - sky(h)[0], x - sky(x)[0]
            b = hs > np.percentile(hs, 95)
            print(f"OIII / H-alpha in the brightest 5 %: {np.median(xs[b] / hs[b]):.2f}; slope only in OIII: +/-{size:.2e} (pixel noise {n:.2e})")
            if o.remove_tilt:
                x = np.where(x != 0, x - pl, 0)
                print("slope removed")
            _save(o.out, "Ha", h, o.force), _save(o.out, "OIII", x, o.force)
        elif o.cmd == "stretch":
            h, x = stretch(_mono(o.ha), _mono(o.oiii), o.sky)
            print(f"median H-alpha {np.median(h[h > 0]):.3f}, OIII {np.median(x[x > 0]):.3f}")
            _save(o.out, "Ha_st", h, o.force), _save(o.out, "OIII_st", x, o.force)
        else:
            y = curves(palette(_mono(o.ha), _mono(o.oiii), o.palette), o.black, o.saturation)
            _save(o.out, f"{o.palette}_starless", y, o.force, True)
            if o.stars:
                s, rg, bg, n = stars(xisf.read(o.stars), o.star_brightness)
                print(f"{n} stars: R/G {rg:.2f}, B/G {bg:.2f} before the white balance; {100 * (s.max(0) >= 1).mean():.3f} % burnt out")
                _save(o.out, f"{o.palette}_stars", screen(y, s), o.force, True)
    except (ConfigError, RuntimeError, ValueError, OSError) as e:
        sys.exit(f"astrokit-dualband: {e}")
