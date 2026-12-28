---
name: astrokit
description: Process integrated deep-sky masters (mono L/R/G/B or colour, one field or a mosaic) from the command line with the astrokit tool, which matches panels to Gaia, fits one joint background with an optional dust-map guide, removes satellite trails, runs SPCC and BlurX/StarX/NoiseXTerminator in a separate PixInsight instance, and renders a finished image. Use when the user wants Claude to process, join, flatten or finish stacked masters itself, asks for a mosaic of panels, a dust-guided gradient fit, or mentions astrokit. Not for Seestar LP or other dual-band filter data (use seestar-dual-band), not for stacking raw frames, and not for guiding the user click by click through PixInsight.
---

# astrokit

From stacked masters to a finished image. You check every stage and choose the look; the commands do the arithmetic.
This file is about judgement. All settings are in `docs/commands.md` in the astrokit folder. If a command doesn't fit the data, do that step another way and keep the checks.
Without BlurXTerminator, StarXTerminator or NoiseXTerminator: `docs/tools.md` has the alternatives, their order and the file names to use.
Background for the person: [Owl Astro guides](https://owlastro.com/guides).

## Run it

The tool folder is the one holding `pyproject.toml` (resolve this skill's real path, then go two levels up).

    uv run --project <tool folder> astrokit init <object folder>      # writes astrokit.toml
    uv run --project <tool folder> astrokit check <object folder>     # then one step at a time
    uv run --project <tool folder> astrokit run <object folder> --from X --to Y

Order: check, align, warp, background, combine, (trails), spcc, rc, finish, render. Everything is logged in `astrokit_work/log.txt`.
`rc` and `trails` take minutes each: run them in the background.

## Rules

- Originals are only read. Never point `work` or `final` at a folder with someone's existing work.
- One stage at a time on a new object. Look at the numbers and the preview images before the next step. Do not use `run` end to end the first time.
- Every result needs a look: open the PNG previews and crops yourself, at full size as well as small.
- Do not overwrite a rendered version. Add `[render.v2]` and keep v1.
- Report what was assumed (filter brand, sensor curve) and what was corrected by hand.
- Whose data is it? Ask or check before anything is published, and credit them.

## What to check per stage

| Stage | Good | If not |
|---|---|---|
| check | Similar star size in all filters; gradient below about 10 % | A modified DSLR under a dark sky should read R > G > B. Another order can mean swapped channels |
| align | 90 % or more matched, residual below 0.2 px, focal length close to the real one | Wrong centre, focal length or pixel size. For wide mosaics raise `radius` |
| warp | Flux scales between about 0.5 and 2 | Large values: different exposure or clouds |
| background | Overlap rms clearly smaller than the faint signal; no warnings | See below |
| combine | No step at the panel edges in `mosaic_*.png` | Refit the background, or use a wider `feather` |
| trails | Every line in `trails.png` is a trail | Raise `threshold` |
| spcc, rc | Log says DONE | Read `spcc.txt` / `rc.txt`. The error is on the last line |
| finish | `brightness unit` is not close to zero, slope of L to RGB is positive | Background is wrong in L or RGB |
| render | Medians near `sky`, zero pixels at 0 and 1 | Change `strength`, `sky` |

## Background: the step that makes or breaks faint dust

Each panel gets its own smooth surface. All panels and filters are tied together where they overlap, and only the surfaces are subtracted.
The dust map (SFD 100 micron, about 6 arcmin resolution) guides the fit. **It is never added to the image.**

- Exclude dense dark clouds, bright nebulae and large galaxies with `exclude_boxes`. A dense cloud is dark in visible light and bright in infrared, so the relation reverses there.
- Read the `dust test` lines. The map helps when the match without the map is clearly above the best mirrored map and k is positive.
- On a warning in most filters: set `dust = false`. Say so in the report.
- The map has a real say in the broad brightness balance. Do not present that balance as independent of it.
- `order = 1` for dark sites or single frames full of nebula. Order 2 only if a round bowl remains. Never higher: it eats nebula.
- The star mask adapts to crowded fields. If the log warns about little free sky, use order 1.

## Trails

Only run this step when trails are visible in the preview. Star spikes and straight filaments can look like lines: open `trails.png`.
A line weaker than about 0.4 x noise cannot be checked by eye, so judge it by its score.

## Look (render settings)

Start with the defaults, view the image, then change one thing at a time.
- `strength`: contrast of the faint light. `sky`: brightness of the background. `saturation`: colour of the starless layer. Keep it subtle.
- `star_brightness` up = more visible faint stars. They must not drown the nebula.
- `green_cut` 0 to 0.8 removes a green or magenta cast in dust. Leave 0 for targets with real OIII.
- `patches` are hand corrections. Use few, and list them in the report.
- The stretch suits faint dust and nebulae. A bright galaxy or nebula core comes out flat: finish those by hand in PixInsight from `astrokit_work/L_nxt.xisf`, `RGB_nxt.xisf` and `RGB_stars.xisf`.

## Traps already met

- NoiseXTerminator rather than MLDenoise on starless images: MLDenoise can leave whole blocks untreated.
- The dark patch chosen automatically for SPCC can be a dark cloud. In such fields set `roi` by hand.
- `colour_surface` removes real, very broad colour differences too. Set it to false when the whole field is one colourful nebula.
- A new PixInsight instance does not know the Gaia files: they come from `[pixinsight]` in the settings.
- This starts from integrated masters. Stack raw frames first (WBPP).

- Bright strips at a sensor edge (mirror box, bad flat) are not gradients: the fit leaves them in. Cut them off with `[canvas] box`.
- Default `strength` is hard for bright Milky Way fields full of dark clouds: start at 0.6 there, or the clouds turn black.

## At the end

Write a `workflow.md` next to the finals: data, settings that differ from the default, numbers from the log, hand corrections, limits.
