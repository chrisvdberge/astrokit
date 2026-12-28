---
name: seestar-dual-band
description: Process Seestar or other colour-camera data shot through a dual-band filter (Seestar LP filter, L-eXtreme, L-Ultimate and similar H-alpha + OIII filters), from stack to finished image, with PixInsight and the astrokit-dualband command. Use when the user has Seestar FITS files of a nebula, mentions the LP or a duo/dual-band filter, wants H-alpha and OIII split, a HOO or Foraxx palette, or has green or red stars from such a filter. Also covers stacking Seestar frames and choosing between NoiseXTerminator and MLDenoise. Not for galaxies or clusters shot without the filter: use normal colour calibration there.
---

# Seestar and dual-band filter data

A dual-band filter lets through H-alpha and OIII only. Red is nearly all H-alpha; green and blue are mostly OIII.
So this is two narrowband images in one colour file, and the usual colour workflow is the wrong one.

The recipe comes from a finished image: the Jellyfish Nebula (IC 443), two panels, 17.4 hours with a Seestar S50.
Values marked (S50) belong to that camera. Measure again for another one.

## Order

| # | Step | How |
|---|---|---|
| 1 | Stack | WBPP, or the app's own stack |
| 2 | Mosaic, if any | solve, put on one canvas, join. Before anything else |
| 3 | Crop | no black or ragged borders left |
| 4 | BlurX, (MLDenoise), StarX | `astrokit-dualband prepare` |
| 5 | Halo of a very bright star, if any | by hand, on the linear starless image |
| 6 | Split into H-alpha and OIII | `astrokit-dualband split` |
| 7 | One stretch for both | `astrokit-dualband stretch` |
| 8 | NoiseX, unless MLDenoise was used | `astrokit-dualband denoise` |
| 9 | Palette and stars | `astrokit-dualband finish` |

**No SPCC before step 6.** The split expects raw sensor colour. SPCC first cost 10 to 26 % of the OIII in a test, most where it was weakest.

```bash
uv run --project <tool folder> astrokit-dualband prepare stack.xisf --crop X Y W H --out work
uv run --project <tool folder> astrokit-dualband split work/starless.xisf --out work
uv run --project <tool folder> astrokit-dualband stretch work/Ha.xisf work/OIII.xisf --out work
uv run --project <tool folder> astrokit-dualband denoise work/Ha_st.xisf work/OIII_st.xisf --out work
uv run --project <tool folder> astrokit-dualband finish work/Ha_st_nxt.xisf work/OIII_st_nxt.xisf --stars work/stars.xisf --black 0.10 --saturation 1.6 --out work
```

The tool folder holds `pyproject.toml` (resolve this skill's real path, then go two levels up).
`prepare` and `denoise` start their own PixInsight and take minutes: run them in the background. Open the PNG after `finish`, at full size too.

## 1. Stacking Seestar frames

- `Stacked_*.fit` from the app is linear and fine for one night. Never start from the JPEG.
- Stack the `Light_*` frames yourself for several nights, a mosaic, or your own choice of frames.
- WBPP: CFA on, pattern Auto (S50: GRBG). No darks: the scope makes its own. Start without flats.
- 10, 30 and 60 s frames can go in one stack: raise the exposure tolerance.
- Rejection: Winsorized sigma for hundreds of frames. Local Normalization on for several nights.
- Keep LP and IRCUT frames apart. The filter is in the file name.

Check before stacking:
- **Duplicates.** Downloads of two days can hold the same files. Compare checksums, not names.
- **Wrong field.** Group the frames by RA/DEC in the header. One night had centred on another bright star.
- **How many frames were really used.** Read it in the WBPP log and report it.

## 2. Mosaics

Solve each panel, MosaicByCoordinates, PhotometricMosaic. No BlurX, NoiseX or colour work before the join.
A joined image can look perfect while OIII has a slope. Tiny differences in green and blue between panels get larger in the split.
Look at the line `slope only in OIII` from `split`. If it is about as large as the pixel noise or larger, use `--remove-tilt` and compare both.

- The slope is what OIII has and H-alpha does not. A real OIII cloud across the whole field looks the same to this test, so check a deep reference image.
- Remove a bright star's halo first: it upsets the fit.

## 3. Crop

BlurX and StarX go wrong next to black borders: bloated stars, and stars left behind. `prepare` refuses such an image.
Take a rectangle where all panels or frames have data.

Be careful with gradient tools. The nebula often fills the small field, and they remove it. A single Jellyfish panel needed none.

## 4. Noise: NoiseX or MLDenoise, each at its own stage

| | NoiseXTerminator | MLDenoise |
|---|---|---|
| Stage | **after the stretch**, on starless H-alpha and OIII | **on linear data with the stars still in**: after BlurX, before StarX |
| Command | `denoise --amount 0.6` | `prepare --mldenoise 0.9`, then skip `denoise` |
| Needs | RC Astro licence | PixInsight 1.9.5 or later and the model file (free download, version 42 or newer) |

- **Never use MLDenoise on a starless or stretched image.** Version 42 left whole blocks untreated there: 31 and 65 % of two starless images, even linear ones.
- `prepare` compares every block before and after, and warns if some were skipped. Take that seriously.
- NoiseX works on linear data too, but did little on the linear H-alpha and OIII of one mosaic. After the stretch it worked well.
- At the same stage and the same number they are about equally strong. The defaults differ: 0.60 and 0.90. Lower amounts are a plain mix with the original.
- On the Jellyfish, MLDenoise 0.9 at its stage looked nearly the same as NoiseX 0.6 at its own. MLDenoise 0.6 left visible colour grain.
- MLDenoise before the split hardly changes the balance of OIII to H-alpha: 3 % at most at 0.6, about 5 % in the brightest part at 0.9.
- Do not use both. Neither removes blotches larger than about 5 px.

MLDenoise needs this in `~/.config/astrokit/config.toml`:

```toml
[pixinsight]
mldenoise_model = "/path/to/MLDenoise_v42.xmlm"
```

BlurX: nonstellar 0.60, star sharpening 0. Star shape is still corrected. Sharpened stars become flat discs after the stretch.

## 5. A very bright star

StarX takes the star and leaves a wide halo. Fit a smooth radial profile to it, only in directions without nebula, and subtract it before the split.
Add a sine and cosine term: a round-only model took away too much on one side.
This is hand work and not in the tool. If you leave the halo in, say so.

## 6. Split

H-alpha = 1.244 R - 0.079 G - 0.014 B, OIII = -0.160 R + 1.272 G + 0.226 B (S50, sensor IMX462).
These are the numbers of the DBXtract script for that sensor. Other cameras need their own: run DBXtract with the right preset, or pass `--coef` with six numbers. Do not use the S50 numbers for another sensor without saying it is a guess.

Is there real OIII? Look at `OIII.xisf` with a hard stretch. If it looks like a weak copy of H-alpha with noise, choose plain colour (step 9).

## 7. Stretch

Both get exactly the same curve; only the sky level of OIII is moved. Two separate autostretches change the balance, and not evenly: on the Heart Nebula they cost the core and rim about a quarter of the OIII.
Want more OIII? That is allowed, but it is a choice. Report it.

## 9. Palette

| Palette | Look | When |
|---|---|---|
| `foraxx` | gold and orange, blue-green OIII | real OIII in the nebula (Jellyfish, Cave) |
| `hoo` | pink and white, blue-green OIII | same, and simpler to explain |
| plain colour | red | hardly any OIII, or a weak and patchy background |

For plain colour: skip the split. Run SPCC on the linear image before StarX (it needs the stars), or set the average star to white. On the Heart Nebula every other palette made the background blotchy.

`--black` darkens the sky and `--saturation` strengthens colour. Both are taste. 0.10 and 1.6 came close to the finished Jellyfish. Show the plain version next to it.

## Stars

Through the filter stars come out green in raw colour (S50: red 0.84 and blue 0.76 of green, 1,306 stars), or too red after SPCC.
`finish --stars` measures the average star, makes it white and gives each star one colour.

- Blue comes from the red/green ratio, because blue and green hold the same light here. It is an estimate. Say so.
- **No highlight protection.** Let the bright cores burn out white. Every way of protecting them (a limit per pixel, a weaker stretch for bright stars, scaling the whole layer) gave flat, coloured discs.
- `--star-brightness` 1000 to 2000. Lower gives fewer faint stars.
- A short set without the filter gives real star colour, if it aligns well enough. Check that first.

## Report

Frames and hours used, crop, noise tool with its amount and stage, slope removed or not, palette, black and saturation, what was done by hand, what was estimated.

## Tested on

One finished target, the Jellyfish mosaic, on one Mac. The split gave the same H-alpha and OIII as DBXtract (correlation 1.000). Star colours came out within 0.02 of the first measurement.
