"""Put every master on one canvas, fit one joint background, and combine."""
import itertools, pickle
import cv2, numpy as np, sep
from . import catalog
from .config import from_plane, to_plane
from .stars import load, terms


# ---------- canvas ----------
def _largest_box(m):
    """Largest all-true rectangle: x0, y0, x1, y1."""
    H, W = m.shape
    hgt, best, box = np.zeros(W + 1, int), 0, (0, 0, 0, 0)
    for y in range(H):
        hgt[:W] = np.where(m[y], hgt[:W] + 1, 0)
        st = []
        for x in range(W + 1):
            x0 = x
            while st and st[-1][1] >= hgt[x]:
                x0, h = st.pop()
                if h * (x - x0) > best:
                    best, box = h * (x - x0), (x0, y - h + 1, x, y + 1)
            st.append((x0, hgt[x]))
    return box


class Canvas:
    """uv = p @ A.T with p the tangent plane (px); u to the left on the sky (east left), v down (north up)."""

    def __init__(s, P):
        z = np.load(P.need("canvas.npz", "warp"))
        s.A, s.u0, s.v0, s.W, s.H, s.P = z["A"], int(z["u0"]), int(z["v0"]), int(z["W"]), int(z["H"]), P

    def plane(s, x, y):
        return np.stack([x + s.u0, y + s.v0], -1) @ s.A

    def sky(s, x, y):
        return from_plane(s.plane(x, y), s.P.ra0, s.P.dec0, s.P.scale)

    def pix(s, ra, dec):
        uv = to_plane(ra, dec, s.P.ra0, s.P.dec0, s.P.scale) @ s.A.T
        return uv[..., 0] - s.u0, uv[..., 1] - s.v0

    def keywords(s, crop=0):
        """Standard TAN solution for image files (first row = top)."""
        k, A = s.P.scale / 3600, s.A
        return [("CTYPE1", "'RA---TAN'", ""), ("CTYPE2", "'DEC--TAN'", ""), ("CRVAL1", s.P.ra0, "deg"), ("CRVAL2", s.P.dec0, "deg"),
                ("CRPIX1", -s.u0 - crop + 1, ""), ("CRPIX2", -s.v0 - crop + 1, ""), ("CD1_1", A[0, 0] * k, ""), ("CD1_2", A[1, 0] * k, ""),
                ("CD2_1", A[0, 1] * k, ""), ("CD2_2", A[1, 1] * k, ""), ("RADESYS", "'ICRS'", ""), ("EQUINOX", 2000.0, "")]


def flux_scales(P, R, log):
    """Brightness of each panel relative to the first, from shared stars, solved for all pairs at once."""
    names, out = list(P.panels), {}
    for c in P.chans:
        rows, y, seen = [], [], {0}
        for a, b in itertools.combinations(range(len(names)), 2):
            ra, rb = R[names[a], c], R[names[b], c]
            _, i, j = np.intersect1d(ra["star"], rb["star"], return_indices=True)
            if len(i) < 30:
                continue
            f1, f2 = ra["flux"][i], rb["flux"][j]
            k = f1 > np.median(f1)
            r = np.log(np.median(f2[k] / f1[k]))
            w = np.sqrt(k.sum())
            q = np.zeros(len(names))
            q[b], q[a] = w, -w
            rows.append(q), y.append(r * w)
        for _ in names:
            for q in rows:
                e = set(np.nonzero(q)[0])
                if e & seen:
                    seen |= e
        if len(seen) < len(names):
            raise RuntimeError(f"{c}: panels {[n for i, n in enumerate(names) if i not in seen]} share too few stars with the others")
        sol = np.zeros(len(names))
        if rows:
            sol[1:] = np.linalg.lstsq(np.array(rows)[:, 1:], np.array(y), rcond=None)[0]
        for n, v in zip(names, sol):
            out[n, c] = float(np.exp(v))
        if len(names) > 1:
            log(f"{c} flux scale: " + ", ".join(f"{n} {out[n, c]:.3f}" for n in names))
    return out


def warp(P, log):
    R = pickle.load(open(P.need("align.pkl", "align"), "rb"))
    rot = P.get("canvas", "rotation", "auto")
    if rot == "auto":
        cor = R[next(iter(P.panels)), P.chans[0]]["corners"]
        d = cor[1] - cor[0]
        rot = (-np.degrees(np.arctan2(d[1], d[0])) + 45) % 90 - 45
    th = np.radians(rot)
    A = -np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    uv = {k: v["corners"] @ A.T for k, v in R.items()}
    box = P.get("canvas", "box")
    if box:
        u0, v0, W, H = box
    else:
        q = 8
        allc = np.vstack(list(uv.values()))
        lo = np.floor(allc.min(0)).astype(int)
        n = (np.ceil((allc.max(0) - lo) / q)).astype(int) + 1
        cover = np.zeros((n[1], n[0]), "u1")
        for pn in P.panels:
            m = np.ones_like(cover)
            for c in P.chans:
                z = np.zeros_like(cover)
                cv2.fillConvexPoly(z, np.round((uv[pn, c] - lo) / q).astype("i4"), 1)
                m &= cv2.erode(z, np.ones((3, 3)))
            cover |= m
        x0, y0, x1, y1 = _largest_box(cover > 0)
        u0, v0, W, H = lo[0] + x0 * q, lo[1] + y0 * q, (x1 - x0) * q, (y1 - y0) * q
    u0, v0, W, H = map(int, (u0, v0, W, H))
    if W < 500 or H < 500:
        raise RuntimeError("the canvas is too small; set [canvas] box")
    np.savez(P.w("canvas.npz"), A=A, u0=u0, v0=v0, W=W, H=H)
    log(f"canvas {W} x {H} px, rotation {rot:.2f} deg, box = [{u0}, {v0}, {W}, {H}]")
    sc = flux_scales(P, R, log)
    pickle.dump(sc, open(P.w("scale.pkl"), "wb"))
    u = np.arange(W, dtype="f8") + u0
    for pn, chans in P.panels.items():
        edge = np.full((H, W), 1e9, "f4")
        for c, src in chans.items():
            a, r = load(src), R[pn, c]
            h, w = a.shape
            mx = np.empty((H, W), "f4")
            my = np.empty((H, W), "f4")
            for y in range(0, H, 256):
                vv = np.arange(y, min(H, y + 256), dtype="f8") + v0
                p = np.stack(np.broadcast_arrays(u[None], vv[:, None]), -1) @ A
                z = terms((p - r["c0"]) / 2000, 3) @ r["inv"]
                mx[y:y + 256], my[y:y + 256] = z[..., 0], z[..., 1]
            o = cv2.remap(a, mx, my, cv2.INTER_LANCZOS4, borderMode=cv2.BORDER_REFLECT)
            lo = cv2.remap(cv2.erode(a, np.ones((3, 3))), mx, my, cv2.INTER_NEAREST, borderMode=cv2.BORDER_REFLECT)
            np.save(P.w(f"w_{pn}_{c}.npy"), np.maximum(o, lo) / np.float32(sc[pn, c]))  # floor stops dark rings round stars
            edge = np.minimum(edge, np.minimum(np.minimum(mx, w - 1 - mx), np.minimum(my, h - 1 - my)))
        np.save(P.w(f"e_{pn}.npy"), edge)
        log(f"panel {pn}: covers {(edge > 0).mean():.1%} of the canvas")


# ---------- background ----------
def star_mask(a, sat, most=0.88):
    """Mask stars above 2 sigma. In crowded fields the limit is raised until some sky is left."""
    el = lambda n: cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (n, n))
    bk = sep.Background(a, bw=48, bh=48)
    d = a - bk.back()
    for level in (2, 3, 4.5, 7, 10, 15, 22, 33):
        m = cv2.dilate((d > level * bk.globalrms).astype("u1"), np.ones((3, 3)))
        m = cv2.dilate(cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((3, 3))), el(9))
        if m.mean() < most:
            break
    big = cv2.dilate(cv2.morphologyEx((a > sat).astype("u1"), cv2.MORPH_OPEN, np.ones((9, 9))), el(181))
    return (m | big) > 0, level


def _cells(a, F=4):
    ny, nx = a.shape
    a = a[:ny // F * F, :nx // F * F].reshape(ny // F, F, nx // F, F).transpose(0, 2, 1, 3).reshape(ny // F, nx // F, -1)
    n = np.isfinite(a).sum(-1)
    return np.where(n >= 2, np.nanmedian(np.where(n[..., None] > 0, a, 0), -1), np.nan)


def excluded(P, cv, x, y, boxes, circles=()):
    """Mask of areas to leave out. Boxes are canvas fractions x0, x1, y0, y1; circles are ra, dec, radius (deg)."""
    m = np.zeros(x.shape, bool)
    for x0, x1, y0, y1 in boxes:
        m |= (x > x0 * cv.W) & (x < x1 * cv.W) & (y > y0 * cv.H) & (y < y1 * cv.H)
    for ra, dec, r in circles:
        cx, cy = cv.pix(ra, dec)
        m |= np.hypot(x - cx, y - cy) < r * 3600 / P.scale
    return m


def _fit(d, sky, T, IR, keep, ow):
    """One surface per panel plus (if IR is given) one shared dust term. Overlaps tie the panels together."""
    names, nt = list(d), T.shape[-1]
    nc = nt * len(names) + (IR is not None)
    rows, y = [], []
    for i, k in enumerate(names):
        g = np.isfinite(d[k]) & keep
        q = np.zeros((g.sum(), nc))
        q[:, i * nt:(i + 1) * nt] = T[g]
        if IR is not None:
            q[:, -1] = IR[g]
        rows.append(q), y.append(d[k][g])
    for i, j in itertools.combinations(range(len(names)), 2):
        g = np.isfinite(d[names[i]]) & np.isfinite(d[names[j]])
        q = np.zeros((g.sum(), nc))
        q[:, i * nt:(i + 1) * nt], q[:, j * nt:(j + 1) * nt] = -T[g], T[g]
        rows.append(ow * q), y.append(ow * (d[names[j]] - d[names[i]])[g])
    Q, Y = np.vstack(rows), np.concatenate(y) / sky
    wt = np.ones(len(Y))
    for _ in range(20):
        s = np.linalg.lstsq(Q * wt[:, None], Y * wt, rcond=None)[0]
        e = Y - Q @ s
        m = 1.4826 * np.median(abs(e)) + 1e-12
        wt = 1 / np.sqrt(1 + (e / (2 * m)) ** 2)
    err = np.sqrt(np.linalg.pinv((Q * wt[:, None]).T @ (Q * wt[:, None]))[-1, -1]) * m
    clean = {k: d[k] / sky - T @ s[i * nt:(i + 1) * nt] for i, k in enumerate(names)}
    ov = [clean[b] - clean[a] for a, b in itertools.combinations(names, 2)]
    ov = np.concatenate([o[np.isfinite(o)] for o in ov]) if ov else np.array([])
    return s, err, clean, ov


def _mean(clean):
    a = np.stack(list(clean.values()))
    n = np.isfinite(a).sum(0)
    return np.where(n > 0, np.nansum(a, 0) / np.maximum(n, 1), np.nan)


def background(P, log):
    cv = Canvas(P)
    B, order = P.get("background", "block", 32), P.get("background", "order", 2)
    use_dust, ow = P.get("background", "dust", True), P.get("background", "overlap_weight", 3)
    ny, nx = cv.H // B, cv.W // B
    e = {k: np.load(P.need(f"e_{k}.npy", "warp"), mmap_mode="r") for k in P.panels}
    M, seen = np.zeros((cv.H, cv.W), bool), np.zeros((cv.H, cv.W), bool)
    for k in P.panels:
        a = np.load(P.w(f"w_{k}_{P.chans[0]}.npy"))
        ok = e[k] > 20
        m, level = star_mask(a, P.get("background", "saturation", 0.55 * float(np.percentile(a, 99.9995))))
        log(f"panel {k}: stars masked above {level} sigma" + (" (crowded field)" if level > 2 else ""))
        M |= m & ok
        seen |= ok
    np.save(P.w("starmask.npy"), M)
    log(f"star mask {M.mean():.1%} of the canvas")
    blk = {}
    for k in P.panels:
        g = ((e[k] > 20) & ~M)[:ny * B, :nx * B]
        n = g.reshape(ny, B, nx, B).sum((1, 3))
        for c in P.chans:
            a = np.load(P.w(f"w_{k}_{c}.npy"))[:ny * B, :nx * B]
            v = np.where(g, a, 0).reshape(ny, B, nx, B).sum((1, 3), dtype="f8")
            blk[k, c] = np.where(n > B * B * 0.15, v / np.maximum(n, 1), np.nan)
    d0 = {c: {k: _cells(blk[k, c]) for k in P.panels} for c in P.chans}
    h, w = next(iter(d0[P.chans[0]].values())).shape
    yy, xx = np.mgrid[0:h, 0:w] + 0.5
    X, Y = xx * 4 * B, yy * 4 * B
    pos = np.stack([xx / w * 2 - 1, yy / h * 2 - 1], -1)
    keep = ~excluded(P, cv, X, Y, P.get("background", "exclude_boxes", []), P.get("background", "exclude_circles", []))
    have = np.any([np.isfinite(v) for v in d0[P.chans[0]].values()], 0)
    log(f"cells with enough free sky: {have.mean():.0%}")
    if have[keep].mean() < 0.5:
        log("   WARNING: little free sky to fit; use order = 1 or a larger [background] block")
    IR = None
    if use_dust:
        IR = catalog.dust(P, *cv.sky(X, Y))
        log(f"dust map outside excluded areas: {np.percentile(IR[keep], 1):.1f} to {np.percentile(IR[keep], 99):.1f} MJy/sr")
        IR = IR - np.median(IR[keep])
    sol = {}
    for c in P.chans:
        sky = np.nanmedian(next(iter(d0[c].values())))
        line = []
        for o in sorted({1, order}):
            s, err, cl, ov = _fit(d0[c], sky, terms(pos, o), IR, keep, ow)
            line.append(f"order {o}: overlap rms {ov.std() * 100:.2f}%" if len(ov) else f"order {o}")
            if o == order:
                sol[c] = s[:terms(pos, o).shape[-1] * len(P.panels)] * sky
                m1 = _mean(cl)
                if IR is not None:
                    line.append(f"dust k {s[-1] * 100:.3f} +/- {err * 100:.3f} %/MJy")
        log(f"{c}: sky {sky:.5f}; " + "; ".join(line))
        if IR is not None:
            _dust_test(d0[c], sky, terms(pos, order), IR, keep, ow, m1, s[-1], c, log)
        np.save(P.w(f"cells_{c}.npy"), m1)
    pickle.dump(dict(sol=sol, order=order, w=w * 4 * B, h=h * 4 * B, panels=list(P.panels)), open(P.w("background.pkl"), "wb"))


def _dust_test(d, sky, T, IR, keep, ow, m1, k, c, log):
    """Is the dust pattern in the data without help from the map, and how much does the map change?"""
    m0 = _mean(_fit(d, sky, T, None, keep, ow)[2])
    g = np.isfinite(m0) & keep

    def corr(b):
        t = T[g]
        r = lambda v: v - t @ np.linalg.lstsq(t, v, rcond=None)[0]
        return np.corrcoef(r(m0[g]), r(b[g]))[0, 1]
    real, fake = corr(IR), max(corr(b) for b in (IR[::-1], IR[:, ::-1], IR[::-1, ::-1]))
    df = (m1 - m0)[g] * 100
    df -= df.mean()
    log(f"   dust test {c}: match without using the map {real:.2f} (best mirrored map {fake:.2f}); using it changes the broad sky by {df.std():.2f}% rms, {abs(df).max():.2f}% max")
    if k <= 0:
        log("   WARNING: more dust gives LESS light here. Exclude dense dark clouds or set dust = false")
    elif real < fake + 0.15:
        log("   WARNING: weak evidence that this map fits the data; compare with dust = false")


def _surface(s, order, cv, hw):
    h, w = hw
    y = (np.arange(cv.H, dtype="f4") + 0.5) / h * 2 - 1
    x = (np.arange(cv.W, dtype="f4") + 0.5) / w * 2 - 1
    out, m = np.zeros((cv.H, cv.W), "f4"), 0
    for i in range(order + 1):
        for j in range(order + 1 - i):
            out += np.float32(s[m]) * (y ** j)[:, None] * (x ** i)[None]
            m += 1
    return out


def combine(P, log):
    cv, b = Canvas(P), pickle.load(open(P.need("background.pkl", "background"), "rb"))
    names = list(P.panels)
    if b["panels"] != names or set(b["sol"]) != set(P.chans):
        raise RuntimeError("the background fit belongs to other panels; run 'background' again")
    sc = pickle.load(open(P.w("scale.pkl"), "rb"))
    M = np.load(P.w("starmask.npy"))
    fea, ped = P.get("mosaic", "feather", 220), P.get("mosaic", "pedestal", 0.01)
    f, edge = {}, {}
    for k in names:
        e = np.load(P.w(f"e_{k}.npy"))
        z = np.clip((e - 6) / fea, 0, 1) if len(names) > 1 else (e > 0).astype("f4")
        f[k], edge[k] = z * z * (3 - 2 * z), e > 50
    nt = (b["order"] + 1) * (b["order"] + 2) // 2
    out = np.zeros((len(P.chans), cv.H, cv.W), "f4")
    noise = {}
    for ci, c in enumerate(P.chans):
        first = min(names, key=lambda k: sc[k, c])  # saturates last on the common scale
        tot, sat, a = np.zeros((cv.H, cv.W), "f4"), np.zeros((cv.H, cv.W), "u1"), {}
        if len(names) > 1:
            for k in names:
                q = np.load(P.w(f"w_{k}_{c}.npy"), mmap_mode="r")
                sat |= (q > 0.55 * np.percentile(q[::3, ::3], 99.9995)).astype("u1")
            sat = cv2.GaussianBlur(cv2.dilate(sat, np.ones((15, 15))).astype("f4"), (0, 0), 4)
        for i, k in enumerate(names):
            p = np.load(P.w(f"w_{k}_{c}.npy")) - _surface(b["sol"][c][i * nt:(i + 1) * nt], b["order"], cv, (b["h"], b["w"]))
            hp = (p[1:, 1:] - p[:-1, 1:] - p[1:, :-1] + p[:-1, :-1]) / 2
            noise[k, c] = s = 1.4826 * float(np.median(abs(hp[edge[k][1:, 1:] & ~M[1:, 1:]])))
            w = f[k] / s ** 2 * 1e-12
            if k != first and len(names) > 1:
                w = np.where(f[first] > 0.9, w * (1 - sat), w)
            out[ci] += w * p
            tot += w
        out[ci] = np.where(tot > 0, out[ci] / np.maximum(tot, 1e-30), 0) + ped
        log(f"{c}: noise " + ", ".join(f"{k} {noise[k, c]:.2e}" for k in names) + f"; uncovered pixels {(tot <= 0).sum()}")
    np.save(P.w("mosaic.npy"), out)
    pickle.dump(noise, open(P.w("noise.pkl"), "wb"))
    (P.work / "mosaic_clean.npy").unlink(missing_ok=True)
    preview(P, out, "mosaic")


def preview(P, a, name):
    from PIL import Image
    f = max(1, int(np.ceil(max(a.shape[1:]) / 1800)))
    for c, x in zip(P.chans, a):
        h, w = x.shape
        x = cv2.resize(x, (w // f, h // f), interpolation=cv2.INTER_AREA)
        lo, hi = np.percentile(x, [0.5, 95])
        Image.fromarray((np.clip((x - lo) / (hi - lo), 0, 1) ** 0.7 * 255).astype("u1")).save(P.w(f"{name}_{c}.png"))
