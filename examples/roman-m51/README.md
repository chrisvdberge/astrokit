# M51 with the Roman Space Telescope

The scripts behind the image in [Real colours from an infrared telescope?](https://owlastro.com/guides/roman-filters-natural-colour), from the public archive tiles to the 14,688 × 9,547 px picture.

This is a worked example, not a general tool. Tile numbers, image size and the framing are those of this one field. For other data, read [the skill](../../skill/space-telescope-colour/SKILL.md) and use these as a pattern.

## Run it

You need about 140 GB of free space, 16 GB of memory and [uv](https://docs.astral.sh/uv/). The download is 113 GB and can be stopped and resumed.

```bash
export ROMAN_M51=/path/to/a/folder
uv run --no-project --with astroquery python 01_download.py
./run.sh
```

| Script | Does |
|---|---|
| `01_download.py` | gets the 330 tiles in `coadds.csv` from MAST (program 1089, 16 December 2026) |
| `02_bin_tiles.py` | 4 × 4 binning, and keeps which exposure and detector each pixel came from |
| `03_join.py` | joins the tiles and undoes the sky level the pipeline chose per tile |
| `04_background.py`, `05_flatten.py` | one level per detector and a smooth surface, fitted on empty sky |
| `06_detector_fit.py`, `07_detector_apply.py` | the gradient inside each detector (F062 and F213), tested on a dither that was left out |
| `08_preview.py`, `09_clean.py` | white balance, a 4320 px preview, repairs of holes and saturated stars |
| `look.py` | the palette and the stretch. **Change this one for another look** |
| `10_full_resample.py`, `11_render_full.py` | the full size, with the same look as the preview |
| `dust_green.py` | how much green the dust takes away compared with blue |

`galmask.npz` hides M51, its companion and the tails from the background fit. `ref_affine.npy` is the framing.

The scripts were run again from the downloaded tiles before they were put here. That took about 40 minutes on a Mac and gave the published image, with differences far too small to see.

## What is estimated

- The smooth red light in the faintest parts comes from F158, because F213 was too uneven there.
- About 2,000 pixels of the preview (small holes, dark specks, 14 saturated star centres) and 1,700 dead pixels at full size are filled from their surroundings.

Data: NASA/STScI, Nancy Grace Roman Space Telescope.
