#!/bin/sh
# The whole route, after 01_download.py. Usage: ROMAN_M51=/path/to/data ./run.sh   (about 40 minutes, 16 GB memory)
set -e
cd "$(dirname "$0")"
R="uv run --no-project --with numpy --with scipy --with asdf --with asdf-astropy --with lz4 --with pillow --with tifffile python -W ignore"
$R 02_bin_tiles.py f062 f158 f213
for f in f062 f158 f213; do $R 03_join.py $f raw; $R 04_background.py $f; $R 05_flatten.py $f; done
$R 06_detector_fit.py f062 f213
for f in f062 f213; do $R 07_detector_apply.py $f; done
$R 08_preview.py; $R 09_clean.py; $R 10_full_resample.py; $R 11_render_full.py; $R dust_green.py
