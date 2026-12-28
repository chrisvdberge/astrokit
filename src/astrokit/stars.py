"""Star detection, master checks, and matching each master to Gaia without a prior solution."""
import pickle
import warnings
import numpy as np, sep
from scipy.spatial import cKDTree
from . import catalog, xisf
from .config import to_plane

sep.set_extract_pixstack(3_000_000)


def terms(p, n):
    return np.stack([p[..., 0] ** i * p[..., 1] ** j for i in range(n + 1) for j in range(n + 1 - i)], -1)


def load(src):
    return xisf.read(src.path)[src.plane].copy(order="C")


def detect(a, k=8):
    bk = sep.Background(a, bw=64, bh=64)
    q = a - bk.back()
    s = sep.extract(q, k * bk.globalrms, minarea=8)
    f = sep.sum_circle(q, s["x"], s["y"], 6.0)[0]
    o = np.argsort(-f)
    s, f = s[o], f[o]
    top = np.percentile(s["peak"], 99.9) if len(s) else 1
    good = (s["flag"] == 0) & (s["peak"] < 0.65 * max(top, float(a.max()) * 0.9)) & (f > 0)
    return np.c_[s["x"], s["y"]], f, good, s, q


def fwhm(q, p, idx):
    """Median full width at half maximum from Moffat fits."""
    from scipy.optimize import curve_fit
    warnings.filterwarnings("ignore", message="Covariance of the parameters")
    yy, xx = np.mgrid[-8:9, -8:9]
    X = (xx.ravel(), yy.ravel())
    mof = lambda X, A, x0, y0, a, b, B: B + A * (1 + ((X[0] - x0) ** 2 + (X[1] - y0) ** 2) / a ** 2) ** -b
    out = []
    for x, y in np.round(p[idx]).astype(int):
        if 10 < x < q.shape[1] - 10 and 10 < y < q.shape[0] - 10:
            v = q[y - 8:y + 9, x - 8:x + 9].ravel()
            try:
                r = curve_fit(mof, X, v, [v.max(), 0, 0, 2, 2.5, 0], maxfev=400)[0]
                out.append(2 * abs(r[3]) * np.sqrt(2 ** (1 / r[4]) - 1))
            except (RuntimeError, ValueError):
                pass
    return float(np.nanmedian(out)) if out else np.nan


def check(P, log):
    """Quality table of the supplied masters."""
    log("panel ch  size        sky      noise    stars FWHM px  arcsec  gradient %")
    for pn, chans in P.panels.items():
        sky = {}
        for c, src in chans.items():
            a = load(src)
            p, f, good, s, q = detect(a)
            hp = (a[1:, 1:] - a[:-1, 1:] - a[1:, :-1] + a[:-1, :-1]) / 2
            noise = 1.4826 * np.median(abs(hp - np.median(hp)))
            g = np.nonzero(good)[0]
            fw = fwhm(q, p, g[len(g) // 12:len(g) // 3][:900:6])
            H, W = a.shape
            b = np.array([[np.median(a[y:y + H // 8, x:x + W // 8][::3, ::3]) for x in range(0, W // 8 * 8, W // 8)] for y in range(0, H // 8 * 8, H // 8)])
            yy, xx = np.mgrid[-1:1:8j, -1:1:8j]
            T = terms(np.stack([xx, yy], -1), 2).reshape(64, -1)
            m = (T @ np.linalg.lstsq(T, b.ravel(), rcond=None)[0])
            sky[c] = np.median(b)
            log(f"{pn:>5} {c}  {W}x{H}  {sky[c]:.5f}  {noise:.2e} {len(s):6d}  {fw:5.2f}   {fw * src.scale:5.2f}   {np.ptp(m) / sky[c] * 100:5.1f}")
        if {"R", "G", "B"} <= set(sky):
            log(f"      sky order: {' > '.join(sorted('RGB', key=lambda c: -sky[c]))}")


def _refine(pc, S, tree, R, t, n=3):
    pr, rad = pc @ R.T + t, 30.0
    k = None
    for it in range(12):
        d, i = tree.query(pr)
        k = d < rad
        m = 1 if it < 5 else n
        if k.sum() < 12:
            return None
        M = np.linalg.lstsq(terms(pc[k] / 2000, m), S[i[k]], rcond=None)[0]
        pr = terms(pc / 2000, m) @ M
        rad = max(1.0, rad * 0.65)
    d, i = tree.query(pr)
    k = d < 1.0
    return M, i, k, float(np.median(d[k])) if k.any() else 9.0


def _quality(fit):
    """Matched fraction of the brighter stars; a wrong match scores near the chance level."""
    if fit is None:
        return 0.0
    k = fit[2]
    return float(k[: min(400, len(k))].mean())


def _vote(pb, S, zoom, n_cat):
    """Try every rotation and both parities; the true one stacks the most star pairs on one offset."""
    A, B, q = S[:n_cat], pb[:200] * zoom, 24.0
    lim = np.abs(A).max() + np.hypot(*np.abs(B).max(0)) + q
    n = int(2 * lim / q) + 2
    out = []
    for par in (1, -1):
        for th in np.radians(np.arange(0, 360, 0.4)):
            R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]) @ np.diag([1, par]) * zoom
            v = ((A[:, None] - (pb[:200] @ R.T)[None]).reshape(-1, 2) + lim) / q
            h = np.bincount(v[:, 0].astype("i4") * n + v[:, 1].astype("i4"), minlength=n * n)
            m = int(h.argmax())
            out.append((int(h[m]), R, np.array([m // n, m % n]) * q - lim + q / 2))
    return sorted(out, key=lambda z: -z[0])[:60]


def align(P, log):
    ra, dec, gm = catalog.gaia(P)
    S = to_plane(ra, dec, P.ra0, P.dec0, P.scale)
    ok = np.isfinite(S).all(1)
    S = S[ok]
    tree = cKDTree(S)
    log(f"Gaia stars: {len(S)}, canvas scale {P.scale:.4f} arcsec/px")
    res = {}
    for pn, chans in P.panels.items():
        seeds = []
        for c, src in chans.items():
            a = load(src)
            H, W = a.shape
            p, f, good, s, _ = detect(a)
            half = np.array([W / 2, H / 2])
            pg, fg = (p[good] - half)[:6000], f[good][:6000]
            zoom = src.scale / P.scale
            best, how = None, "seed"
            for foc, R, t in seeds:
                if foc == src.focal:
                    best = max(best, _refine(pg, S, tree, R, t), key=_quality) if best else _refine(pg, S, tree, R, t)
            if _quality(best) < 0.4:
                how = "blind"
                area = np.pi * np.nanmax(np.hypot(*S.T)) ** 2 / (H * W * zoom ** 2)
                for mult in (1.0, 2.5):
                    for v, R, t in _vote(p - half, S, zoom, int(min(len(S), max(150, 200 * area * mult), 4000))):
                        fit = _refine(pg, S, tree, R, t)
                        if _quality(fit) > _quality(best):
                            best = fit
                        if _quality(best) > 0.6:
                            break
                    if _quality(best) > 0.4:
                        break
            if _quality(best) < 0.4:
                raise RuntimeError(f"panel {pn} {c}: no reliable match with Gaia (best {_quality(best):.0%} of stars). "
                                   "Check ra/dec, focal, pixel, or raise [target] radius")
            M, i, k, med = best
            sky = S[i[k]]
            c0 = sky.mean(0)
            Inv = np.linalg.lstsq(terms((sky - c0) / 2000, 3), pg[k] + half, rcond=None)[0]
            back = np.hypot(*(terms((sky - c0) / 2000, 3) @ Inv - pg[k] - half).T)
            cor = terms((np.array([[0, 0], [W - 1, 0], [W - 1, H - 1], [0, H - 1]]) - half) / 2000, 3) @ M
            fl = np.sqrt(abs(np.linalg.det(np.stack([M[4], M[1]])))) / 2000 * P.scale  # scale at the centre
            log(f"{pn} {c}: {k.sum()} stars, {_quality(best):.0%} of bright ones matched, residual {np.median(back):.3f} px, {fl:.4f} arcsec/px, focal {206.264806 * src.pixel / fl:.1f} mm ({how})")
            res[pn, c] = dict(c0=c0, inv=Inv, corners=cor, star=i[k], flux=fg[k])
            j = np.linalg.lstsq(np.c_[pg[k], np.ones(k.sum())], sky, rcond=None)[0]
            seeds.append((src.focal, j[:2].T, j[2]))
    pickle.dump(res, open(P.w("align.pkl"), "wb"))
