"""Clean the starless image, combine L with colour, stretch, add stars, export."""
import pickle
import cv2, numpy as np
from scipy.ndimage import gaussian_filter1d
from . import xisf
from .config import ConfigError
from .mosaic import Canvas, excluded
from .stars import terms

RENDER = dict(strength=1.0, saturation=0.55, sky=0.17, star_brightness=250, star_gamma=1.12, star_saturation=1.5)
LOOK = 0.42  # brightness where the soft shoulder starts


def _glows(st, layers, P, log):
    """Remove leftover glow round bright stars with a smooth, always-decreasing radial profile."""
    H, W = st.shape
    lim, cut0 = P.get("finish", "glow_threshold", 0.08), P.get("finish", "glow_cut", 0.9)
    own = P.get("finish", "glow_stars", [])
    b = cv2.GaussianBlur(st, (0, 0), 6)
    pts = []
    for _ in range(16):
        y, x = map(int, np.unravel_index(b.argmax(), b.shape))
        if b[y, x] < lim:
            break
        pts.append((x, y, float(b[y, x])))
        cv2.circle(b, (x, y), 90, 0, -1)
    halo = np.zeros((H, W), bool)
    for x, y, s in pts:
        cut = next((g["cut"] for g in own if np.hypot(x - g["x"], y - g["y"]) < 60), cut0)
        soft = cut < 0.5
        R = int(np.clip(330 * np.sqrt(s / 0.4), 170, 430))
        y0, y1, x0, x1 = max(0, y - R), min(H, y + R + 1), max(0, x - R), min(W, x + R + 1)
        yy, xx = np.mgrid[y0:y1, x0:x1]
        r = np.hypot(yy - y, xx - x)
        ri, nb = (r / 6).astype(int), R // 6
        if not soft:
            halo[y0:y1, x0:x1] |= r < R * 0.8
        for a in layers:
            t = a[y0:y1, x0:x1]
            p = np.array([np.percentile(t[(ri == q) & (r < R)], 25 if soft else 40) for q in range(nb)])
            p = gaussian_filter1d(p, 2.0)
            p = np.minimum.accumulate(np.maximum(p - p[-6:].mean(), 0))
            t -= (cut * np.interp(r / 6 - 0.5, np.arange(nb), p) * np.clip((R - r) / (R * 0.35), 0, 1)).astype("f4")
        log(f"glow at x {x} y {y}: strength {s:.2f}, cut {cut:.0%}")
    return halo


def _colour_surface(C, l, P, cv, halo, log):
    """Remove smooth colour differences left per panel. Brightness is not changed."""
    F, H, W = 16, *C.shape[1:]
    h, w = H // F, W // F
    rs = lambda a: cv2.resize(a.astype("f4"), (w, h), interpolation=cv2.INTER_AREA)
    names, fea = list(P.panels), P.get("mosaic", "feather", 220)
    noise = pickle.load(open(P.w("noise.pkl"), "rb"))
    ws = []
    for k in names:
        z = np.clip((np.load(P.w(f"e_{k}.npy")) - 6) / fea, 0, 1)
        ws.append(rs(z * z * (3 - 2 * z)) / noise[k, P.chans[0]] ** 2 * 1e-12)
    tot = np.sum(ws, 0) + 1e-9
    ws = [z / tot for z in ws]
    yy, xx = np.mgrid[0:h, 0:w]
    ex = P.get("finish", "colour_exclude_boxes", P.get("background", "exclude_boxes", []))
    keep = ~((rs(halo) > 0.2) | excluded(P, cv, xx * F, yy * F, ex, P.get("background", "exclude_circles", [])))
    T = terms(np.stack([xx / w * 2 - 1, yy / h * 2 - 1], -1), 3)
    G = np.concatenate([T * z[..., None] for z in ws], -1)
    c = np.stack([rs(x) for x in C])
    X = np.concatenate([G, l[..., None]], -1)[keep]
    sd = X.std(0).clip(1e-6)
    A = X / sd
    for i in range(3):
        d = (c[i] - c.mean(0))[keep]
        wt = np.ones(len(d))
        for _ in range(12):
            Q = A * wt[:, None]
            s = np.linalg.solve(Q.T @ Q + len(d) * 2e-3 * np.eye(Q.shape[1]), Q.T @ (d * wt))
            r = d - A @ s
            wt = 1 / np.sqrt(1 + (r / (1.5 * 1.4826 * np.median(abs(r)) + 1e-12)) ** 2)
        s = s / sd
        C[i] -= cv2.resize((G @ s[:-1]).astype("f4"), (W, H), interpolation=cv2.INTER_CUBIC)
        log(f"colour surface {'RGB'[i]}: spread {d.std():.2e} -> {r.std():.2e}")
    return keep, rs


def finish(P, log):
    cv = Canvas(P)
    halo = np.zeros((cv.H, cv.W), bool)
    get = lambda n: xisf.read(P.need(n, "rc"))
    st = get("L_stars.xisf")[0] if "L" in P.chans else get("RGB_stars.xisf").max(0)
    C = get("RGB_nxt.xisf") if "R" in P.chans else None
    L = get("L_nxt.xisf")[0] if "L" in P.chans else None
    layers = []
    if L is not None:
        L -= np.median(L[::7, ::7])
        layers.append(L)
    if C is not None:
        C -= np.median(C[:, ::7, ::7], axis=(1, 2))[:, None, None]
        layers += list(C)
    halo = _glows(st, layers, P, log)
    if C is None:
        O = np.repeat(L[None], 3, 0)
    else:
        small = lambda a: cv2.resize(a, (cv.W // 16, cv.H // 16), interpolation=cv2.INTER_AREA)
        lum = small(L if L is not None else C.mean(0))
        keep, rs = np.ones(lum.shape, bool), small
        if P.get("finish", "colour_surface", True):
            keep, rs = _colour_surface(C, lum, P, cv, halo, log)
        Y = C.mean(0)
        bl = P.get("finish", "chroma_blur", 3.5 if L is not None else 1.5)
        chroma = np.stack([cv2.GaussianBlur(x - Y, (0, 0), bl) for x in C])
        if L is not None:
            sl = np.polyfit(rs(L)[keep], rs(Y)[keep], 1)
            log(f"L to RGB brightness: slope {sl[0]:.3f}")
            if sl[0] <= 0.05:
                raise RuntimeError("L and RGB do not agree in the faint parts; check the background fit")
            Y = L * sl[0] + sl[1]
        O = Y + chroma
    O = O.astype("f4")
    Y = O.mean(0)
    Ys = cv2.GaussianBlur(Y, (0, 0), 8)[::4, ::4]
    U = float(np.percentile(Ys, 95) - np.percentile(Ys, 50))
    # unit: how far the brighter faint structure rises above the middle of the image
    log(f"brightness unit {U:.3e}")
    core = cv2.GaussianBlur((Y > 5.05 * U).astype("f4"), (0, 0), 5).clip(0, 0.2) * 5
    gc = P.get("finish", "green_cut", 0.0)
    if C is not None and gc:
        t = O[1] - (O[0] + O[2]) / 2
        ts = cv2.GaussianBlur(t, (0, 0), 25)
        cut = gc * (ts + 0.7 * (t - ts)) * (1 - core)
        O[1] -= cut * 2 / 3
        O[0] += cut / 3
        O[2] += cut / 3
    for q in P.get("finish", "patches", []):
        if not {"x", "y", "rx", "ry"} <= set(q) or set(q) - {"x", "y", "rx", "ry", "neutral", "darken"}:
            raise ConfigError("a patch needs x, y, rx, ry and may have neutral (0-1) and darken (in brightness units)")
        yy, xx = np.mgrid[0:cv.H, 0:cv.W].astype("f4")
        m = np.exp(-(((xx - q["x"]) / q["rx"]) ** 2 + ((yy - q["y"]) / q["ry"]) ** 2) ** 1.35)
        Y = O.mean(0)
        O[:] = Y + (O - Y) * (1 - q.get("neutral", 0) * m) - m * q.get("darken", 0) * U
        log(f"hand patch {q}")
    np.savez(P.w("finish.npz"), O=O, core=core, U=U)


def stretch(O, core, U, strength, saturation, sky, **_):
    """Exponential for faint light, a power law above, then a soft shoulder. Colour is a ratio, so it keeps its hue."""
    k, b = 0.632 * strength / U, 1.38  # knee in brightness units
    Y, knee = O.mean(0), b * U
    z = np.where(Y < knee, k * Y, k * knee + np.log1p(np.maximum(k * (Y - knee), 0)) * 0.6)
    out = np.empty_like(O)
    for i in range(3):
        r = sky * np.exp(z + k * saturation * (1 - 0.5 * core) * np.clip(O[i] - Y, -1.6 * U, 2.07 * U))
        out[i] = np.where(r < LOOK, r, LOOK + 0.55 * (1 - np.exp(-(r - LOOK).clip(0) / 0.55)))
    return out


def stars(S, star_brightness, star_gamma, star_saturation, **_):
    """Asinh stars with white cores and coloured halos."""
    I = S.max(0)
    top = 0.75 * max(float(np.percentile(I, 99.9995)), 1e-6)
    x = np.clip(np.arcsinh(star_brightness * I) / np.arcsinh(star_brightness * top), 0, 1) ** star_gamma
    soft = np.stack([cv2.GaussianBlur(c, (0, 0), 1.2) for c in S])
    hue = 0.4 * S / np.maximum(I, 1e-6) + 0.6 * soft / np.maximum(soft.max(0), 1e-6)
    mu = hue.mean(0)
    s = 0.55 + (star_saturation - 0.55) * np.clip((0.95 - x) / 0.45, 0, 1)
    hue = np.clip(mu + (hue - mu) * s, 0, None)
    return x * hue / np.maximum(hue.max(0), 1)


def render(P, log, only=None, force=False):
    import tifffile
    from PIL import Image, ImageCms
    z = np.load(P.need("finish.npz", "finish"))
    O, core, U, cv = z["O"], z["core"], float(z["U"]), Canvas(P)
    S = xisf.read(P.need("RGB_stars.xisf" if "R" in P.chans else "L_stars.xisf", "rc")).clip(0)
    S = np.repeat(S, 3, 0) if len(S) == 1 else S
    icc = ImageCms.ImageCmsProfile(ImageCms.createProfile("sRGB")).tobytes()
    P.final.mkdir(parents=True, exist_ok=True)
    versions = P.raw.get("render") or {"v1": {}}
    if only and only not in versions:
        raise ConfigError(f"no [render.{only}] in the settings file")
    for n, o in versions.items():
        if only and n != only:
            continue
        if set(o) - set(RENDER) - {"crop"}:
            raise ConfigError(f"[render.{n}]: unknown setting {set(o) - set(RENDER) - {'crop'}}")
        q, crop = {**RENDER, **o}, o.get("crop", 14)
        base = P.final / f"{P.name.replace(' ', '')}_{n}"
        if base.with_name(base.name + ".xisf").exists() and not force:
            raise ConfigError(f"{base.name}.xisf already exists; use a new version name or --force")
        F = 1 - (1 - stretch(O, core, U, **q)) * (1 - stars(S, **q))
        F = F.clip(0, 1)[:, crop:cv.H - crop, crop:cv.W - crop].astype("f4")
        med = np.median(F[:, ::4, ::4], axis=(1, 2)).round(4)
        log(f"{n}: {q}")
        log(f"{n}: {F.shape[2]} x {F.shape[1]}, median {med.tolist()}, pixels at 0: {int((F <= 0).any(0).sum())}, at 1: {int((F >= 1).any(0).sum())}")
        xisf.write(f"{base}.xisf", F, cv.keywords(crop))
        a = F.transpose(1, 2, 0)
        tifffile.imwrite(f"{base}.tif", (a * 65535 + 0.5).astype("u2"), photometric="rgb", compression="deflate", predictor=True, iccprofile=icc)
        s = min(1, 2400 / max(a.shape[:2]))
        b = cv2.resize(a, None, fx=s, fy=s, interpolation=cv2.INTER_AREA)
        for img, t in ((a, "full"), (b, "2400")):
            Image.fromarray((img.clip(0, 1) * 255 + 0.5).astype("u1")).save(f"{base}_{t}.jpg", quality=93, subsampling=0, icc_profile=icc)
