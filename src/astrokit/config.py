"""Project settings: one astrokit.toml per object, plus optional machine settings."""
import math, tomllib
from pathlib import Path

MACHINE = Path.home() / ".config/astrokit/config.toml"
SECTIONS = {
    "target": {"name", "ra", "dec", "radius", "gaia_limit", "epoch"},
    "optics": {"focal", "pixel"},
    "paths": {"work", "final"},
    "canvas": {"ra", "dec", "scale", "rotation", "box"},
    "background": {"order", "dust", "block", "exclude_boxes", "exclude_circles", "overlap_weight", "saturation"},
    "mosaic": {"feather", "pedestal"},
    "trails": {"threshold", "max_per_channel"},
    "spcc": {"red", "green", "blue", "qe", "white", "roi"},
    "rc": {"L", "RGB"},
    "finish": {"glow_threshold", "glow_cut", "glow_stars", "colour_surface", "colour_exclude_boxes", "chroma_blur", "green_cut", "patches"},
    "render": None, "panel": None, "pixinsight": {"app", "library", "scripts", "gaia_dr3", "gaia_dr3sp", "timeout"},
}
CH = ["L", "R", "G", "B"]


class ConfigError(Exception):
    pass


class Source:
    def __init__(s, path, plane, focal, pixel):
        s.path, s.plane, s.focal, s.pixel = path, plane, focal, pixel
        s.scale = 206.264806 * pixel / focal  # arcsec/px


class Project:
    def __init__(s, path):
        s.path = Path(path).resolve()
        if s.path.is_dir():
            s.path /= "astrokit.toml"
        if not s.path.exists():
            raise ConfigError(f"no settings file: {s.path}")
        s.raw = tomllib.loads(s.path.read_text())
        s.machine = tomllib.loads(MACHINE.read_text()) if MACHINE.exists() else {}
        for k, v in s.raw.items():
            if k not in SECTIONS:
                raise ConfigError(f"unknown section [{k}]")
            bad = set(v) - SECTIONS[k] if SECTIONS[k] else set()
            if bad:
                raise ConfigError(f"unknown setting in [{k}]: {', '.join(sorted(bad))}")
        for sec, key in (("target", "name"), ("target", "ra"), ("target", "dec"), ("optics", "focal"), ("optics", "pixel")):
            if key not in s.raw.get(sec, {}):
                raise ConfigError(f"[{sec}] {key} is required")
        if not s.raw.get("panel"):
            raise ConfigError("at least one [[panel]] is required")
        s.root = s.path.parent
        s.name = s.get("target", "name")
        s.work = s.root / s.get("paths", "work", "astrokit_work")
        s.final = s.root / s.get("paths", "final", "astrokit_final")
        s.ra0 = s.get("canvas", "ra", s.get("target", "ra"))
        s.dec0 = s.get("canvas", "dec", s.get("target", "dec"))
        s.panels = {}
        for i, p in enumerate(s.raw["panel"]):
            name = str(p.get("name", i + 1))
            if name in s.panels or not name.replace("-", "").isalnum():
                raise ConfigError(f"panel name {name!r} must be unique, letters and digits only")
            src = {}
            for key, val in p.items():
                if key == "name":
                    continue
                if key not in CH + ["RGB"]:
                    raise ConfigError(f"panel {name}: unknown channel {key}; use L, R, G, B or RGB")
                val = {"file": val} if isinstance(val, str) else val
                f = s.root / val["file"]
                if not f.exists():
                    raise ConfigError(f"panel {name}: file not found: {f}")
                a = val.get("focal", s.get("optics", "focal")), val.get("pixel", s.get("optics", "pixel"))
                for j, c in enumerate("RGB" if key == "RGB" else [key]):
                    if c in src:
                        raise ConfigError(f"panel {name}: channel {c} given twice")
                    src[c] = Source(f, j if key == "RGB" else 0, *a)
            s.panels[name] = {c: src[c] for c in CH if c in src}
        sets = {tuple(p) for p in s.panels.values()}
        if len(sets) > 1:
            raise ConfigError("all panels need the same channels")
        s.chans = list(sets.pop())
        if s.chans not in (["L"], ["R", "G", "B"], CH):
            raise ConfigError("channels must be L, RGB or LRGB")
        first = next(iter(s.panels.values()))[s.chans[0]]
        s.scale = s.get("canvas", "scale", first.scale)

    def get(s, sec, key, default=None):
        return s.raw.get(sec, {}).get(key, default)

    def pi(s, key, default=None):
        """PixInsight setting: project file first, then machine file."""
        return s.get("pixinsight", key, s.machine.get("pixinsight", {}).get(key, default))

    def w(s, name):
        s.work.mkdir(parents=True, exist_ok=True)
        return s.work / name

    def need(s, name, step):
        f = s.work / name
        if not f.exists():
            raise ConfigError(f"{name} is missing; run 'astrokit {step}' first")
        return f


def to_plane(ra, dec, ra0, dec0, scale):
    """Sky (deg) to tangent plane, in pixels of the given scale: x east, y north."""
    import numpy as np
    r, d, r0, d0 = np.radians(ra), np.radians(dec), math.radians(ra0), math.radians(dec0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    x = np.cos(d) * np.sin(r - r0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c
    return np.stack([np.where(c > 0, x, np.nan), np.where(c > 0, y, np.nan)], -1) * 180 / np.pi * 3600 / scale


def from_plane(p, ra0, dec0, scale):
    import numpy as np
    xi, et = np.moveaxis(np.radians(np.asarray(p) * scale / 3600), -1, 0)
    d0 = math.radians(dec0)
    rho = np.cos(d0) - et * np.sin(d0)
    ra = ra0 + np.degrees(np.arctan2(xi, rho))
    dec = np.degrees(np.arctan2(np.sin(d0) + et * np.cos(d0), np.hypot(xi, rho)))
    return ra % 360, dec
