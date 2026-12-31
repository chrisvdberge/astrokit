"""Checks on synthetic data: no downloads, no PixInsight."""
import pickle
import numpy as np, pytest
from astrokit import mosaic, stars, trails, xisf
from astrokit.config import ConfigError, Project, from_plane, to_plane

LOG = lambda m: None


def project(d, extra="", panels=1, name="t"):
    for i in range(panels):
        xisf.write(d / f"p{i}.xisf", np.full((60, 80), 0.1))
    t = '[target]\nname="t"\nra=350.0\ndec=60.0\n[optics]\nfocal=500\npixel=5\n' + extra
    t += "".join(f'[[panel]]\nname="{i}"\nL="p{i}.xisf"\n' for i in range(panels))
    (d / "astrokit.toml").write_text(t)
    return Project(d)


def test_xisf_roundtrip(tmp_path):
    a = np.random.default_rng(1).random((3, 40, 50)).astype("f4")
    xisf.write(tmp_path / "a.xisf", a, [("OBJECT", "a \"b\" & c", "")])
    assert np.array_equal(xisf.read(tmp_path / "a.xisf"), a)
    assert xisf.shape(tmp_path / "a.xisf") == (3, 40, 50)


def test_plane_roundtrip_across_ra_zero():
    ra, dec = np.array([359.5, 0.5, 1.0]), np.array([59.0, 61.0, 60.2])
    r, d = from_plane(to_plane(ra, dec, 0.0, 60.0, 2.0), 0.0, 60.0, 2.0)
    assert np.allclose((r - ra + 180) % 360 - 180, 0, atol=1e-9) and np.allclose(d, dec, atol=1e-9)


@pytest.mark.parametrize("parity,angle", [(1, 37.0), (-1, 205.0)])
def test_blind_match(parity, angle):
    from scipy.spatial import cKDTree
    g = np.random.default_rng(3)
    S = g.uniform(-4000, 4000, (3000, 2))
    t = np.radians(angle)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]) @ np.diag([1, parity])
    off = np.array([900.0, -700.0])
    pix = (S - off) @ R  # inverse of p @ R.T + off
    keep = (abs(pix[:, 0]) < 2000) & (abs(pix[:, 1]) < 1500)
    pb = pix[keep] + g.normal(0, 0.1, (keep.sum(), 2))
    tree = cKDTree(S)
    best = max((stars._refine(pb, S, tree, R2, o) for _, R2, o in stars._vote(pb, S, 1.0, 1500)), key=stars._quality)
    assert stars._quality(best) > 0.95 and best[3] < 0.3


def test_joint_background_recovers_surfaces_and_dust():
    g = np.random.default_rng(5)
    h, w = 40, 60
    y, x = np.mgrid[0:h, 0:w]
    pos = np.stack([x / w * 2 - 1, y / h * 2 - 1], -1)
    T = stars.terms(pos, 2)
    ir = np.sin(x / 4.0) * np.cos(y / 5.0)
    d, true = {}, {}
    for k, sl in (("a", np.s_[:, :36]), ("b", np.s_[:, 26:])):
        c = g.normal(0, 0.02, T.shape[-1])
        c[0] += 1
        z = np.full((h, w), np.nan)
        z[sl] = (T @ c + 0.01 * ir + g.normal(0, 3e-4, (h, w)))[sl]
        d[k] = z
    s, err, clean, ov = mosaic._fit(d, 1.0, T, ir, np.ones((h, w), bool), 3)
    assert abs(s[-1] - 0.01) < 3e-4 and ov.std() < 6e-4
    assert abs(np.nanmean(ov)) < 2e-4


def test_trail_removed_and_nebula_kept(tmp_path):
    P = project(tmp_path)
    g = np.random.default_rng(7)
    H, W = 900, 1200
    y, x = np.mgrid[0:H, 0:W].astype("f4")
    neb = 0.004 * np.exp(-((x - 600) ** 2 + (y - 450) ** 2) / 2 / 150 ** 2)
    base = (0.05 + neb + g.normal(0, 1e-3, (H, W))).astype("f4")
    t = np.radians(63.0)
    line = 1e-3 * np.exp(-((x * np.cos(t) + y * np.sin(t) - 700) / 1.5) ** 2 / 2)
    np.save(P.w("mosaic.npy"), (base + line)[None].astype("f4"))
    trails.trails(P, LOG)
    out = np.load(P.w("mosaic_clean.npy"))[0]
    on = line > 5e-4
    assert abs((out - base)[on].mean()) < 0.7e-4
    assert abs((out - base)[~on].mean()) < 1e-5


def test_clean_image_is_untouched_by_trails(tmp_path):
    P = project(tmp_path)
    a = (0.05 + np.random.default_rng(8).normal(0, 1e-3, (1, 900, 1200))).astype("f4")
    np.save(P.w("mosaic.npy"), a)
    trails.trails(P, LOG)
    assert np.array_equal(np.load(P.w("mosaic_clean.npy")), a)


def test_flux_scales_chain_and_missing_overlap(tmp_path):
    P = project(tmp_path, panels=3)
    f = np.random.default_rng(2).lognormal(0, 1, 300)
    R = {("0", "L"): dict(star=np.arange(0, 120), flux=f[:120]), ("1", "L"): dict(star=np.arange(60, 220), flux=2 * f[60:220]),
         ("2", "L"): dict(star=np.arange(150, 300), flux=3 * f[150:300])}
    s = mosaic.flux_scales(P, R, LOG)
    assert np.allclose([s[k, "L"] for k in "012"], [1, 2, 3])
    R["2", "L"] = dict(star=np.arange(1000, 1100), flux=f[:100])
    with pytest.raises(RuntimeError):
        mosaic.flux_scales(P, R, LOG)


def test_settings_errors(tmp_path):
    with pytest.raises(ConfigError, match="unknown setting"):
        project(tmp_path, "[background]\nordre=2\n")
    with pytest.raises(ConfigError, match="unknown section"):
        project(tmp_path, "[bacground]\norder=2\n")


def test_dualband():
    import pytest
    from astrokit import dualband as d
    r = np.random.default_rng(3)
    y, x = np.mgrid[:600, :600].astype("f4")
    ha = 2e-3 * np.exp(-((x - 300) ** 2 + (y - 260) ** 2) / 2 / 90 ** 2) + 1e-3
    o = 0.4 * (ha - 1e-3) + 1.3e-3
    rgb = np.tensordot(np.linalg.pinv(np.array(d.SENSORS["imx462"])), np.stack([ha, o]), 1).astype("f4")
    h2, o2 = d.split(rgb, d.SENSORS["imx462"])
    assert np.allclose(h2, ha, atol=1e-6) and np.allclose(o2, o, atol=1e-6)
    n = r.normal(0, 1e-5, (2, 600, 600)).astype("f4")
    # a slope that only OIII has is found, and the nebula stays
    slope = 4e-5 * (x / 600 - .5)
    pl, size, _ = d.tilt(ha + n[0], o + slope + n[1])
    assert np.abs(pl - slope).max() < 6e-6
    # equal light stays equal, and less noise does not mean a harder stretch
    a, b = d.stretch(ha + n[0], ha + 3e-4 + n[1])
    assert abs(a[250:270, 290:310].mean() - b[250:270, 290:310].mean()) < 0.01
    c, _ = d.stretch(ha + n[0] / 5, ha + n[1] / 5)
    assert abs(c[250:270, 290:310].mean() - a[250:270, 290:310].mean()) < 0.02
    for p in ("foraxx", "hoo"):
        z = d.palette(a, b, p)
        assert z.shape == (3, 600, 600) and np.isfinite(z).all()
    # skipped blocks show up as untouched grain
    g = n[:1] * 0.2
    g[:, :200, :200] = n[:1, :200, :200]
    k = d.grain_left(n[:1], g)
    assert abs((k > 0.9).mean() - 4 / 36) < 1e-6 and abs(np.median(k) - 0.2) < 0.02
    # stars: greenish average star becomes white, bright cores are allowed to clip
    s = np.zeros((3, 600, 600), "f4")
    for i, j in r.integers(20, 580, (150, 2)):
        s += np.array([0.84, 1, 0.76], "f4")[:, None, None] * r.uniform(0.01, 0.5) * np.exp(-((x - i) ** 2 + (y - j) ** 2) / 4)
    q, rg, bg, m = d.stars(s)
    assert abs(rg - 0.84) < 0.03 and abs(bg - 0.76) < 0.03 and q.max() > 0.9
    with pytest.raises(ValueError):
        d.split(rgb[:1], d.SENSORS["imx462"])


def test_halo_and_dark_colour():
    import pytest
    from astrokit import dualband as d
    r = np.random.default_rng(5)
    y, x = np.mgrid[:900, :1000].astype("f4")
    R, T = np.hypot(x - 600, y - 450), np.arctan2(y - 450, x - 600)
    glow = 6e-5 * np.clip(1 - R / 300, 0, 1) * (1 + 0.25 * np.sin(T))      # lopsided on purpose
    neb = 2e-4 * np.exp(-((x - 200) ** 2 + (y - 450) ** 2) / 2 / 70 ** 2)  # nebula on the left
    im = np.stack([6e-3 + glow * k + neb + r.normal(0, 1e-5, R.shape) for k in (1, .8, .7)]).astype("f4")
    M, tab = d.halo(im, 600, 450, radius=320, nebula=(180, 55))
    for ch, k in enumerate((1, .8, .7)):
        e = np.abs(M[ch] - glow * k)[R > 30]
        assert np.percentile(e, 99) < 6e-6
        assert np.nanmax(np.abs(tab[ch][1])) < 3e-6 and np.isnan(tab[ch][1][2])
    assert M[:, R > 330].max() == 0
    p = d.patch(im - M, 600, 450, 40, 0)
    assert np.array_equal(p[:, R > 60], (im - M)[:, R > 60]) and np.isfinite(p).all()
    with pytest.raises(ValueError):
        d.patch(im, 990, 450, 40, 0)
    # colour leaves the dark part, not the bright part
    z = np.full((3, 100, 100), 0.1, "f4")
    z[0] += 0.02
    z[:, 60:] = np.array([0.6, 0.4, 0.3], "f4")[:, None, None]
    q = d.curves(z, dark_colour=0.35)
    assert np.ptp(q[:, 5, 5]) < 0.5 * np.ptp(z[:, 5, 5]) and np.allclose(q[:, 90, 5], z[:, 90, 5], atol=1e-5)


def test_space_telescope_palettes():
    import importlib.util, pathlib
    p = pathlib.Path(__file__).parents[1] / "skill/space-telescope/palettes.py"; s = importlib.util.spec_from_file_location("palettes", p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
    one = np.ones((40, 40)); r, g, b = m.less_green(np.stack([.2 * one, .8 * one, .8 * one]), 1)      # teal gas: green comes down, red and blue stay
    assert np.allclose(g, .5) and np.allclose(r, .2) and np.allclose(b, .8)
    dust = np.stack([.8 * one, .45 * one, .2 * one]); assert np.allclose(m.less_green(dust, 1), dust)      # orange dust stays
    gas = m.gas_and_knots(one, 0 * one, .04 * one, .15 * one); star = m.gas_and_knots(one, one, one, one)
    assert gas[2].mean() > 1.3 * gas[0].mean() and np.allclose(star, 1, atol=.01)      # gas blue, stars neutral
