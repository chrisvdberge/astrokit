# The Helix with the Roman Space Telescope

Two parts of the route behind [The Helix Nebula with Roman](https://owlastro.com/guides/helix-with-roman). The rest is the same as for the [Cygnus Wall](../roman-cygnus-wall/README.md).

- **`two_sky_grids.py`**: the archive divides the sky into areas, each with its own grid of tiles. The Helix lies on a border, and the second grid is turned by about 1.2 degrees. This puts its full-size pixels straight into the 4 × 4 bins of the first grid, without interpolation, so without dark rings around sharp stars. Tile numbers and reference points are those of this field.
- **The colours**: `gas_and_knots` in [`palettes.py`](../../skill/space-telescope/palettes.py). Smooth gas blue, knots gold, and stars apart through F158, where the gas is almost dark.

Program 1089, 17 December 2026: 225 tiles, 113 GB, F062 F087 F106 F158 F184. Data: NASA/STScI, Nancy Grace Roman Space Telescope.
