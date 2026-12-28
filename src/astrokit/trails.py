"""Find faint straight lines (satellites) in the combined image and subtract their profile."""
import cv2, numpy as np, sep
from scipy.ndimage import gaussian_filter1d


def light_mask(a):
    """Free sky for trail finding: only clear stars are masked, so long lines keep enough pixels."""
    bk = sep.Background(a, bw=48, bh=48)
    m = ((cv2.GaussianBlur(a, (0, 0), 1) - bk.back()) > 1.5 * bk.globalrms).astype("u1")
    m = cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((3, 3), "u1"))
    return cv2.dilate(m, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7))) == 0


def _residual(x, g, wt):
    r = np.where(g, x - cv2.GaussianBlur(np.where(g, x, 0), (0, 0), 12) / wt, 0)
    s = 1.4826 * float(np.median(abs(r[g])))
    return r, s


def _candidates(q, g, F=3, count=14):
    """Strongest distinct straight lines in a reduced image: (score, angle, distance)."""
    h, w = q.shape[0] // F, q.shape[1] // F
    num = q[:h * F, :w * F].reshape(h, F, w, F).sum((1, 3))
    cnt = g[:h * F, :w * F].reshape(h, F, w, F).sum((1, 3)).astype("f4")
    k = cnt > 2
    Y, X = (v.astype("f4") for v in np.nonzero(k))
    num, cnt, out = num[k], cnt[k], []
    for th in np.radians(np.arange(0, 180, 0.12)):
        rho = (X * np.float32(np.cos(th)) + Y * np.float32(np.sin(th)) + h + w).astype("i4")
        S, C = np.bincount(rho, num), np.bincount(rho, cnt)
        z = np.where(C > 600, S / np.sqrt(np.maximum(C, 1)), 0)
        for m in np.argpartition(z, -3)[-3:]:
            out.append((float(z[m]), th, (m + 0.5 - h - w) * F + 1))
    out.sort(key=lambda c: -c[0])
    pick = []
    for z, th, r0 in out:
        if all(abs(th - p[1]) > 0.012 or abs(r0 - p[2]) > 60 for p in pick):
            pick.append((z, th, r0))
        if len(pick) == count:
            break
    return pick


def _refine(q, g, xx, yy, th, r0):
    near = (abs(xx * np.cos(th) + yy * np.sin(th) - r0) < 40) & g
    X, Y, Q = xx[near], yy[near], q[near]
    best, one = (0.0, th, r0), np.ones(6)  # 3 px wide window in 0.5 px bins
    for t in th + np.radians(np.arange(-0.15, 0.151, 0.01)):
        i = ((X * np.cos(t) + Y * np.sin(t) - r0 + 60) * 2).astype("i4").clip(0, 239)
        S = np.convolve(np.bincount(i, Q, 240), one, "same")
        C = np.convolve(np.bincount(i, minlength=240), one, "same")
        v = (S / np.sqrt(C + 1))[104:137]
        m = int(v.argmax())
        if v[m] > best[0]:
            best = (float(v[m]), t, r0 + (m + 104) / 2 - 60)
    return best


def _subtract(x, s, g, xx, yy, th, rho):
    """Take away the average cross-profile, with a strength that varies slowly along the line."""
    d = xx * np.cos(th) + yy * np.sin(th) - rho
    l = -xx * np.sin(th) + yy * np.cos(th)
    side = g & (abs(d) > 7)  # background without the line itself
    r = x - cv2.GaussianBlur(np.where(side, x, 0), (0, 0), 12) / np.maximum(cv2.GaussianBlur(side.astype("f4"), (0, 0), 12), 1e-3)
    k = (abs(d) < 9) & g
    L0, L1 = l[k].min(), l[k].max()
    nl = int((L1 - L0) // 60) + 1
    li, di = ((l[k] - L0) // 60).astype(int), (d[k] + 9).astype(int).clip(0, 17)
    amp = r[k].clip(-4 * s, 4 * s)
    ps = np.bincount(di, amp, 18) / np.maximum(np.bincount(di, minlength=18), 1)
    ps = np.maximum(ps - np.median(np.r_[ps[:4], ps[-4:]]), 0)
    ps /= max(ps.max(), 1e-9)
    pw, sm = ps[di], lambda v: gaussian_filter1d(np.bincount(li, v, nl), 2)
    A = np.maximum(sm(amp * pw) / np.maximum(sm(pw * pw), 1e-6), 0)
    along = lambda v: np.interp((v - L0) / 60 - 0.5, np.arange(nl), A)
    kk = (abs(d) < 8.5) & (l >= L0) & (l <= L1)
    x[kk] -= (np.interp(d[kk] + 8.5, np.arange(18), ps) * along(l[kk])).astype("f4")
    t = L0 + 60 * (A.argmax() + 0.5)
    return int((ps > 0.5).sum()), float(A.max() / s), (rho * np.cos(th) - t * np.sin(th), rho * np.sin(th) + t * np.cos(th))


def trails(P, log):
    a = np.load(P.need("mosaic.npy", "combine"))
    limit, most = P.get("trails", "threshold", 14.0), P.get("trails", "max_per_channel", 12)
    _, H, W = a.shape
    yy, xx = np.mgrid[0:H, 0:W].astype("f4")
    shots = []
    for x, c in zip(a, P.chans):
        g = light_mask(x.copy())
        wt = np.maximum(cv2.GaussianBlur(g.astype("f4"), (0, 0), 12), 1e-3)
        n, top = 0, 0.0
        for _ in range(3):
            r, s = _residual(x, g, wt)
            found, top = 0, 0.0
            for _, th, r0 in _candidates(np.clip(r / s, -3, 4), g):
                q = np.clip(r / s, -3, 4)
                v, th, r0 = _refine(q, g, xx, yy, th, r0)
                if v < limit or n >= most:
                    top = max(top, v)
                    continue
                before = x.copy()
                width, peak, (cx, cy) = _subtract(x, s, g, xx, yy, th, r0)
                r, s = _residual(x, g, wt)
                n, found = n + 1, found + 1
                log(f"{c}: line strength {v:.1f}, angle {np.degrees(th) % 180:.2f}, width {width} px, peak {peak:.2f} x noise, near x {cx:.0f} y {cy:.0f}")
                x0, y0 = int(np.clip(cx - 400, 0, max(W - 800, 0))), int(np.clip(cy - 200, 0, max(H - 400, 0)))
                box = np.s_[y0:y0 + 400, x0:x0 + 800]
                shots.append((before[box].copy(), x[box].copy(), s))
            if not found or n >= most:
                break
        log(f"{c}: {n} line(s) removed; strongest left {top:.1f} (limit {limit}); searched {g.mean():.0%} of the image")
    np.save(P.w("mosaic_clean.npy"), a)
    P.w("trails.png").unlink(missing_ok=True)
    if shots:
        from PIL import Image
        rows = []
        for b, aft, s in shots:
            view = lambda z: np.clip((cv2.GaussianBlur(z, (0, 0), 2) - np.median(b)) / (3 * s) + 0.4, 0, 1)
            pair = np.zeros((400, 1610), "f4")
            pair[:b.shape[0], :b.shape[1]], pair[:b.shape[0], 810:810 + b.shape[1]] = view(b), view(aft)
            rows.append(pair)
        Image.fromarray((np.vstack(rows) * 255).astype("u1")).save(P.w("trails.png"))
        log("check trails.png (left before, right after): each line must be a trail, not a filament or a star spike")
