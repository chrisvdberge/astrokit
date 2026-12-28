"""Downloads: Gaia DR3 stars and the SFD 100 micron dust map, both from NASA/IPAC IRSA.
Only sky coordinates are sent. Results are cached in the work folder."""
import re, ssl, urllib.parse, urllib.request
import certifi, numpy as np

TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
DUST = "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust"


def _get(url, timeout=300):
    if not url.startswith("https://irsa.ipac.caltech.edu/"):
        raise ValueError(f"unexpected download address: {url}")
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "astrokit/0.1"}), timeout=timeout,
                                context=ssl.create_default_context(cafile=certifi.where())) as r:
        return r.read()


def gaia(P):
    """ra, dec (at the epoch of the image), G magnitude, sorted bright to faint."""
    f = P.w("gaia.csv")
    if not f.exists():
        rad = P.get("target", "radius")
        if rad is None:
            from . import xisf
            src = next(iter(P.panels.values()))[P.chans[0]]
            _, h, w = xisf.shape(src.path)
            rad = np.hypot(h, w) / 2 * src.scale / 3600 * (1.25 if len(P.panels) == 1 else 2.2)
        lim = P.get("target", "gaia_limit", 16.5)
        q = ("SELECT ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec FROM gaia_dr3_source WHERE "
             f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{P.ra0},{P.dec0},{rad:.4f}))=1 AND phot_g_mean_mag<{lim}")
        d = _get(TAP + "?" + urllib.parse.urlencode({"QUERY": q, "FORMAT": "csv"}))
        if not d.lstrip().startswith(b"ra,"):
            raise RuntimeError("Gaia download failed: " + d[:300].decode("utf8", "replace"))
        f.write_bytes(d)
    g = np.atleast_2d(np.genfromtxt(f, delimiter=",", skip_header=1))
    g = g[np.isfinite(g[:, 2])]
    yr = P.get("target", "epoch", 2016.0) - 2016.0
    dec = g[:, 1] + np.nan_to_num(g[:, 5]) * yr / 3.6e6
    ra = g[:, 0] + np.nan_to_num(g[:, 4]) * yr / 3.6e6 / np.cos(np.radians(g[:, 1]))
    o = np.argsort(g[:, 2])
    return ra[o], dec[o], g[o, 2]


def dust(P, ra, dec):
    """SFD 100 micron brightness (MJy/sr) at the given positions."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    f = P.w("i100.fits")
    if not f.exists():
        size = max(3.0, min(37.5, 2.4 * float(np.nanmax(np.hypot((ra - P.ra0 + 180) % 360 - 180, 0) * np.cos(np.radians(dec)) + abs(dec - P.dec0)))))
        x = _get(DUST + "?" + urllib.parse.urlencode({"locstr": f"{P.ra0} {P.dec0} equ j2000", "regSize": f"{size:.2f}"})).decode("utf8", "replace")
        u = [v.strip() for v in re.findall(r"https?://[^\s<]+\.fits", x) if "i100" in v.lower()]
        if not u:
            raise RuntimeError("no 100 micron map in the DUST answer: " + x[:300])
        f.write_bytes(_get(re.sub(r"^https?://irsa\.ipac\.caltech\.edu(:\d+)?/+", "https://irsa.ipac.caltech.edu/", u[0])))
    h = fits.open(f)[0]
    px, py = WCS(h.header).all_world2pix(ra, dec, 0)
    ny, nx = h.data.shape
    if px.min() < 0 or py.min() < 0 or px.max() > nx - 1 or py.max() > ny - 1:
        raise RuntimeError("the dust map does not cover the whole image; delete i100.fits and check [target] ra/dec")
    return map_coordinates(h.data.astype(float), [py, px], order=3)
