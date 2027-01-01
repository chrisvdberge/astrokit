# The Cygnus Wall with the Roman Space Telescope

The scripts behind the image in [The Cygnus Wall with Roman](https://owlastro.com/guides/cygnus-wall-with-roman), from the public archive tiles to the 4826 × 4826 px picture. It shows the route for a nebula in a rich star field: no empty sky, stars split from the nebula, and stars calibrated apart.

This is a worked example, not a general tool. Tile numbers, image size and the scratch are those of this one field. For other data, read [the skill](../../skill/space-telescope/SKILL.md) and use these as a pattern.

## Run it

You need about 60 GB of free space, 16 GB of memory, [uv](https://docs.astral.sh/uv/), and PixInsight with StarXTerminator and NoiseXTerminator. The download is 38 GB and can be stopped and resumed.

```bash
export ROMAN_WALL=/path/to/a/folder
uv run --no-project --with astroquery python 01_download.py
./run.sh
```

PixInsight somewhere else than on a Mac in the usual place? Set `PIXINSIGHT` to the program.

| Script | Does |
|---|---|
| `01_download.py` | gets the 96 tiles in `coadds.csv` from MAST (program 1089, 17 and 18 December 2026) |
| `02_bin_tiles.py` | 4 × 4 binning, and keeps which exposure and detector each pixel came from |
| `03_boxes.py`, `04_join_small.py` | detector outlines, and a small join with the pipeline's sky level undone |
| `detectors.py`, `05_flatten.py` | level, slope and edge profile per detector, next to a free smooth map for the nebula; then applied at full size |
| `06_repair.py` | missing star centres, bad pixels, and a stretch that can be undone |
| `07_pixinsight.py` | star removal, then a second pass and noise reduction on the nebula only |
| `08_star_colours.py` | the brightness of the typical star in each filter |
| `09_look.py` | palette, stretch and stars. **Change this one for another look**, or try `filter_order` or `gas_red` |

The scripts were run again from the downloaded tiles before they were put here. That took 17 minutes on a Mac and gave the same image.

`08_star_colours.py` measures the levelled filters and finds slightly different numbers than the ones in `09_look.py` (0.100 and 1.957 against 0.098 and 1.987), which came from an earlier join. The difference is too small to see.

## What is estimated

- 249 star centres over the four filters have no data and are filled from the edge of the hole, rising towards the middle. They are not measurements.
- About 7,500 dark and 240 wild pixels are filled from their neighbours.
- A scratch in the bottom right corner (about 2,000 px) is replaced by its smooth surroundings.
- There is no empty sky in the frame, so very wide and faint differences in brightness are not reliable. One faint detector edge is left in the bottom right corner.

Data: NASA/STScI, Nancy Grace Roman Space Telescope.
