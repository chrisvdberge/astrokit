#!/bin/sh
# The whole route, after 01_download.py. Usage: ROMAN_WALL=/path/to/data ./run.sh   (about 17 minutes, 16 GB memory, PixInsight with StarXTerminator and NoiseXTerminator)
set -e
cd "$(dirname "$0")"
R="uv run --no-project --with numpy --with scipy --with asdf --with asdf-astropy --with astropy --with lz4 --with pillow --with tifffile --with xisf python -W ignore"
F="f062 f106 f184 f213"
$R 02_bin_tiles.py $F; $R 03_boxes.py $F; $R 04_join_small.py $F
$R detectors.py $F; $R 05_flatten.py $F
$R 06_repair.py; $R 07_pixinsight.py split; $R 07_pixinsight.py denoise
$R 08_star_colours.py; $R 09_look.py carina
