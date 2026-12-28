import argparse, sys, time, warnings
from pathlib import Path
from . import finish, mosaic, pi, stars, trails
from .config import ConfigError, Project

STEPS = {"check": stars.check, "align": stars.align, "warp": mosaic.warp, "background": mosaic.background, "combine": mosaic.combine,
         "trails": trails.trails, "spcc": pi.spcc, "rc": pi.rc, "finish": finish.finish, "render": finish.render}
HELP = """steps, in order:
  check       table of noise, star size, gradient per master
  align       match every master to Gaia DR3
  warp        place everything on one canvas, match brightness
  background  one joint fit: smooth surface per panel + dust map
  combine     join the panels
  trails      optional: remove satellite trails (only if you see them)
  spcc        PixInsight: plate solve and colour calibration
  rc          PixInsight: BlurXTerminator, StarXTerminator, NoiseXTerminator
  finish      leftover glows and colour, combine L with RGB
  render      stretch, stars, export
other:
  init        write a starter astrokit.toml
  run         several steps: --from X --to Y (trails is skipped unless --trails)
  curves      search filter and sensor names: astrokit curves optolong"""
START = '''# astrokit settings. File names are relative to this file. Originals are only read.
[target]
name = "MyTarget"
ra = 0.0            # degrees, J2000, centre of the whole image
dec = 0.0
epoch = 2026.5      # year of the photos (for star motions)
# radius = 2.0      # degrees of sky to download; needed for wide mosaics

[optics]
focal = 400.0       # mm
pixel = 3.76        # micron

[[panel]]           # one block per panel
name = "1"
L = "L.xisf"
R = "R.xisf"
G = "G.xisf"
B = "B.xisf"
# RGB = "RGB.xisf"                                      # one colour file instead of R, G, B
# RGB = { file = "RGB.xisf", focal = 541, pixel = 5.95 } # from another telescope

[background]
order = 2           # 1 = tilt, 2 = tilt and bowl
dust = true         # use the SFD dust map; see the 'dust test' lines in the log
# exclude_boxes = [[0.1, 0.4, 0.3, 0.7]]  # x0, x1, y0, y1 as fractions: dense dark clouds, big galaxies, bright nebulae
# exclude_circles = [[83.8, -5.4, 0.5]]   # ra, dec, radius in degrees

[spcc]
red = "Optolong R"
green = "Optolong G"
blue = "Optolong B"
qe = "Ideal QE curve"
# roi = [x0, y0, x1, y1]                  # clean sky, canvas pixels

[render.v1]
strength = 1.0
saturation = 0.55
sky = 0.17
'''


def main(argv=None):
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    ap = argparse.ArgumentParser(prog="astrokit", description="From integrated masters to a finished image.", epilog=HELP, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=[*STEPS, "init", "run", "curves"], metavar="command")
    ap.add_argument("project", nargs="?", default=".", help="folder with astrokit.toml, or the file itself (for curves: search text)")
    ap.add_argument("--from", dest="a", choices=STEPS, default="check")
    ap.add_argument("--to", dest="b", choices=STEPS, default="render")
    ap.add_argument("--trails", action="store_true", help="run: include the trails step")
    ap.add_argument("--version", help="render: only this version")
    ap.add_argument("--force", action="store_true", help="render: overwrite an existing version")
    o = ap.parse_args(argv)
    try:
        if o.command == "init":
            f = Path(o.project) / "astrokit.toml"
            if f.exists():
                raise ConfigError(f"{f} already exists")
            f.write_text(START)
            return print(f"wrote {f}")
        if o.command == "curves":
            class Bare:  # needs machine settings only
                def pi(s, k, d=None):
                    import tomllib
                    from .config import MACHINE
                    return (tomllib.loads(MACHINE.read_text()) if MACHINE.exists() else {}).get("pixinsight", {}).get(k, d)
            q = "" if o.project == "." else o.project.lower()
            for f in ("filters.xspd", "white-references.xspd"):
                print(f + ":", *[k for k in pi.curves(Bare(), f) if q in k.lower()], sep="\n  ")
            return
        P = Project(o.project)
        names = list(STEPS)
        todo = [o.command]
        if o.command == "run":
            i, j = names.index(o.a), names.index(o.b)
            if i > j:
                raise ConfigError("--from comes after --to")
            todo = [s for s in names[i:j + 1] if s != "trails" or o.trails]
        with open(P.w("log.txt"), "a") as fh:
            def log(m):
                print(m, flush=True)
                fh.write(str(m) + "\n")
                fh.flush()
            for s in todo:
                t = time.time()
                log(f"== {s}  {time.strftime('%Y-%m-%d %H:%M')}")
                STEPS[s](P, log, o.version, o.force) if s == "render" else STEPS[s](P, log)
                log(f"   {time.time() - t:.0f} s")
    except (ConfigError, RuntimeError, ValueError, OSError) as x:
        sys.exit(f"astrokit: {x}")
