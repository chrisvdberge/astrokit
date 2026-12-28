# astrokit

Takes integrated deep-sky masters and makes a finished image: joins panels, fits the background, removes satellite trails, runs PixInsight for the parts it does best, and renders the result.

It works for one field or a mosaic, mono L/R/G/B or colour cameras, and L and RGB from different telescopes. It starts from stacked masters, not from raw frames.

There is a separate route for [Seestar and dual-band filter data](#seestar-and-dual-band-filters): it splits H-alpha and OIII and makes a HOO or Foraxx image.

## Examples

Straight from the tool, without retouching afterwards. More about both, next to the versions finished by hand: [docs/examples.md](docs/examples.md).

**Dual-band:** the Jellyfish Nebula (IC 443), Seestar S50 with the LP filter, 17.4 hours in two panels.

[![Jellyfish Nebula made with astrokit-dualband](docs/jellyfish.jpg)](docs/examples.md#dual-band-the-jellyfish-nebula)

**Broadband:** the dark cloud Lupus III, mono L and colour RGB from two telescopes, 52 + 52 frames of 10 minutes.

[![Lupus III made with astrokit](docs/lupus3.jpg)](docs/examples.md#broadband-lupus-iii)

## What you need

- [uv](https://docs.astral.sh/uv/) (installs Python and the packages by itself)
- PixInsight with your own licence, and the Gaia DR3 and DR3/SP files, for `spcc`
- BlurXTerminator, StarXTerminator and NoiseXTerminator with your own licences, for `rc`
- Internet once per object, for the Gaia stars and the dust map (NASA/IPAC IRSA). Only sky coordinates are sent.

**Early version.** It has been used on one Mac (Apple Silicon, PixInsight 1.9.6) and on three objects: a two-panel LRGB mosaic, a single LRGB field and a two-panel Seestar mosaic with the LP filter. The default paths for Windows and Linux are untested. Keep a copy of your masters.

## Machine settings

`~/.config/astrokit/config.toml`:

```toml
[pixinsight]
gaia_dr3 = "/path/to/gdr3/*.xpsd"
gaia_dr3sp = "/path/to/gdr3sp/*.xpsd"
mldenoise_model = "/path/to/MLDenoise_v42.xmlm"   # only for MLDenoise
# app, library, scripts: only if PixInsight is not in the usual place
```

## Install

```bash
git clone https://github.com/chrisvdberge/astrokit.git
cd astrokit
```

## Use

```bash
uv run astrokit init "/path/to/object"
```

Fill in `astrokit.toml`, then run the steps one by one:

| Step | What it does | Look at |
|---|---|---|
| `check` | noise, star size and gradient of each master | the table |
| `align` | matches each master to Gaia, without a prior plate solution | matched %, residual |
| `warp` | one canvas, panels on the same brightness scale | flux scales |
| `background` | one joint fit: smooth surface per panel, guided by a dust map | overlap rms, dust test, warnings |
| `combine` | joins the panels by noise, with soft edges | `mosaic_*.png` |
| `trails` | optional: finds and removes satellite trails | `trails.png` |
| `spcc` | plate solve and colour calibration in PixInsight | log |
| `rc` | BlurX, StarX, NoiseX in PixInsight | log |
| `finish` | removes leftover star glows and colour blotches, combines L and RGB | log |
| `render` | stretch, stars, XISF + 16-bit TIFF + JPEG | the image |

`astrokit run <folder> --from X --to Y` runs several. PixInsight runs as a separate instance; one you have open is not touched.
Your masters are only read. Results go to `astrokit_work/` (several GB, may be deleted afterwards) and `astrokit_final/`.

## Settings

Everything has a default except target, optics and panels.

| Section | Setting (default) | Meaning |
|---|---|---|
| target | name, ra, dec; epoch (2016), radius (auto), gaia_limit (16.5) | radius in degrees, larger for wide mosaics; lower the limit in the Milky Way |
| optics | focal (mm), pixel (micron) | per file: `RGB = { file = "x.xisf", focal = 541, pixel = 5.95 }` |
| paths | work, final | folders, relative to the settings file |
| canvas | rotation (auto), scale (auto), box (auto), ra, dec | box = [u0, v0, width, height] in px, as printed by `warp` |
| background | order (2), dust (true), block (32), overlap_weight (3), saturation (auto) | |
| | exclude_boxes, exclude_circles | boxes: x0, x1, y0, y1 as fractions 0-1. Circles: ra, dec, radius in degrees |
| mosaic | feather (220 px), pedestal (0.01) | |
| trails | threshold (14), max_per_channel (12) | |
| spcc | red, green, blue, qe, white (Average Spiral Galaxy), roi (auto) | find names with `astrokit curves optolong` |
| rc.L, rc.RGB | sharpen_stars, sharpen_nonstellar, denoise, denoise_color | |
| finish | glow_threshold (0.08), glow_cut (0.9), glow_stars | glow_stars = [{ x, y, cut }] for stars inside real nebula |
| | colour_surface (true), colour_exclude_boxes, chroma_blur, green_cut (0) | |
| | patches | hand corrections: [{ x, y, rx, ry, neutral, darken }] in canvas px |
| render.NAME | strength (1), saturation (0.55), sky (0.17), crop (14) | one section per version |
| | star_brightness (250), star_gamma (1.12), star_saturation (1.5) | |

See `examples/`: a template for a mosaic, and the real settings of a single field from two telescopes.

## Seestar and dual-band filters

For colour data through the Seestar LP filter or another H-alpha + OIII filter. It needs no settings file.
Start from the linear stack **without** SPCC, because the split needs raw sensor colour.

| Step | What it does |
|---|---|
| `astrokit-dualband prepare stack.xisf` | PixInsight: BlurX and StarX. `--crop X Y W H` cuts off empty borders, `--mldenoise 0.9` runs MLDenoise in between |
| `astrokit-dualband halo starless.xisf --star X Y` | only with a very bright star: fits and removes the glow StarX leaves. `--nebula ANGLE HALFWIDTH` keeps the nebula out of the fit |
| `astrokit-dualband split starless.xisf` | H-alpha and OIII; reports a slope that only OIII has, `--remove-tilt` takes it out |
| `astrokit-dualband stretch Ha.xisf OIII.xisf` | the same curve for both |
| `astrokit-dualband denoise Ha_st.xisf OIII_st.xisf` | PixInsight: NoiseX. Skip this after MLDenoise |
| `astrokit-dualband finish Ha OIII --stars stars.xisf` | Foraxx or HOO palette, white balance for the stars, PNG and XISF. `--dark-colour 0.35 --neutral` calms the sky |

NoiseX and MLDenoise belong at different stages. MLDenoise skips parts of starless and stretched images, so it runs on the linear image with the stars in.

The split numbers are for the Seestar S50 (IMX462). For another camera, pass your own with `--coef`.
All steps write to `dualband/`, or to `--out`. The reasons and pitfalls are in `skill/seestar-dual-band/SKILL.md`, and a worked example with all commands is in [docs/examples.md](docs/examples.md#dual-band-the-jellyfish-nebula).

## How the background works

The hard part of faint dust is that it is weaker than the gradient. A flexible fit removes both.

1. Stars are masked and the free sky is averaged in small blocks.
2. For each filter, each panel gets its own surface (tilt, or tilt and bowl). In overlaps two panels see the same sky, so any difference must come from the surfaces.
3. One extra term follows the SFD 100 micron dust map (Schlegel, Finkbeiner & Davis 1998), so the surfaces do not absorb the dust.
4. Only the surfaces are subtracted. The map never enters the picture, but it does influence the broad brightness balance.
5. The `dust test` checks if the dust pattern is in your data without the map, against mirrored maps as a control.

## Limits

- The stretch is made for faint dust and nebulae. Bright cores come out flat.
- The main route does L, R, G and B only. Narrowband only through the dual-band route, and no SHO.
- No distortion beyond third order, so very wide lenses may not fit.
- Several XISF compression types work; files saved with sub-blocks do not.
- A finished image still needs a human eye.

## Claude skills

`skill/astrokit/` tells Claude how to use the main route and what to check, `skill/seestar-dual-band/` does that for Seestar and dual-band data. Link them into your skills folder:

```bash
ln -s "$PWD/skill/astrokit" ~/.claude/skills/astrokit
ln -s "$PWD/skill/seestar-dual-band" ~/.claude/skills/seestar-dual-band
```

## Tests

```bash
uv run pytest
```

## How it was made

The code was written by Claude, an AI model, from what came out of processing Christian van den Berge's images together. The story is on [Owl Astro](https://owlastro.com/guides/teaching-an-ai-to-process).

## Licence

MIT, see `LICENSE`. PixInsight and the RC Astro tools are separate products with their own licences, and this project isn't connected to them.

## Credits

Gaia DR3: ESA/Gaia/DPAC. Dust map: Schlegel, Finkbeiner & Davis (1998), through the NASA/IPAC Infrared Science Archive.
The split of dual-band data uses the IMX462 numbers of the DBXtract script for PixInsight. The Foraxx palette is a public PixelMath formula.
Filter, sensor and white-reference curves are read from your own PixInsight installation and are not included here.
