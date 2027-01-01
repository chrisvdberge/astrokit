---
name: space-telescope
description: Process public space telescope data (Roman, and in the same way Hubble, JWST or Euclid) from archive tiles to a finished picture - choosing and downloading tiles, joining them, levelling detectors, repairing star centres and bad pixels, splitting stars from a nebula, calibrating stars, and choosing a colour palette on purpose. Use when the user wants to process Roman, Hubble, JWST or Euclid data, asks which filter should be red, green or blue, sees panel edges or black star centres in such data, wants neutral stars without spoiling the gas, wants NASA's colour order, or has yellow dust lanes in a galaxy. Not for the user's own telescope data; use astrokit or seestar-dual-band there.
---

# Space telescope data, from tiles to picture

The tiles are calibrated, but they are not ready. Expect detector edges, empty star centres and odd pixels. And the filters are not red, green and blue, so the palette is a choice: make it visible, check it, and write it down.

Tested on four objects, all Roman. For Hubble, JWST or Euclid the reasoning is the same, but nothing was tested.

| Object | Type | What it teaches | More |
|---|---|---|---|
| M51 | galaxy | green blended from two filters, levelling on empty sky | [guide](https://owlastro.com/guides/roman-filters-natural-colour), `examples/roman-m51/` |
| Antennae | merging galaxies | plain filter order was right at once with F158, F087, F062 | [guide](https://owlastro.com/guides/antennae-with-roman) |
| Helix | planetary nebula | gas and knots in their own colours, two sky grids | [guide](https://owlastro.com/guides/helix-with-roman), `examples/roman-helix/` |
| Cygnus Wall | nebula full of stars | no empty sky, stars split and calibrated apart, NASA's colour order | [guide](https://owlastro.com/guides/cygnus-wall-with-roman), `examples/roman-cygnus-wall/` |

**Which route?** Galaxy with empty sky around it: follow M51. Nebula that fills the frame: follow the Cygnus Wall.

Work step by step. Show the filters in black and white first, then a small colour test, and only then the full size.

## 1. Look before you download

- Get the list of files first: filters, exposure time, coverage, sizes. Say how large the download is and ask. The four objects were 38 to 113 GB.
- Draw the tiles on a photo of the object, the user's own if there is one. It shows what you need, and it's a good picture for a write-up.
- Check that every filter covers every part. Look for a second sky grid (another prefix in the tile name): those tiles are turned a little and can't be put side by side. See `examples/roman-helix/two_sky_grids.py`.
- One tile position can have several files, from different passes. You need all of them.
- Use the archive's own client. For MAST that is `astroquery`; plain requests were refused. Make the download resumable and check sizes afterwards.
- Agree on the output scale. Binning 4 × 4 (0.22″ per pixel) keeps everything workable.

## 2. Join the tiles

- Average only pixels with positive weight. Negative weights gave M51 a dark ring around its core.
- Archive tiles can each have their own sky level. Look in the metadata for the level that was subtracted per exposure and detector, and undo it. In M51 that was most of the "gradient".
- **Name every exposure with its pass.** Different passes number their exposures from 1. Without the pass in the name, two exposures share one level and the edges stay.
- Before you blame an exposure or stray light, look at the single frames.

## 3. Level the detectors

One level per detector and exposure, plus a slope and a profile along the edges where needed. Each filter gets its own fit. Then:

- **With empty sky** (galaxies): mask the object, companions and tails generously, and fit a smooth surface of degree 2. Measure a faint tail before and after. If it gets weaker, the fit is eating it.
- **Without empty sky** (nebulae): don't mask the nebula. Fit it as a free smooth map together with the detectors. Detector edges are sharp and gas is not, so the two can be told apart. Script: `examples/roman-cygnus-wall/detectors.py`.
- What this costs: light that is very wide and very faint is no longer reliable. Say so.
- Check with the dark parts stretched hard: before, after, and the difference. In the difference you should see detectors, not the object.
- An edge that looks too straight can still be real. Look if it is in the tiles before every step of your own.

## 4. Repair

- **Star centres.** Bright stars have no data in the middle. Fill the hole from the star's own edge, brighter towards the middle. Only do this for holes that were empty in the archive and have a bright rim.
- **White dots beside gaps.** A real star has a glow around it, a bad pixel doesn't.
- **Dark pixels.** Compare with the *darkest* neighbour. Compared with the median of the neighbours, 95,000 pixels per filter looked bad in the Cygnus Wall, and most were just the gaps between stars. The strict test left about 2,000.
- **The same odd shape in several places** is the camera: one flaw on one detector, moved by the dither.
- Count every repair, and stop if the number is surprising.

## 5. Split the stars from the nebula

For a nebula in a star field this makes the difference. Do it after the repairs.

1. Stretch with a curve you can undo, such as arcsinh, with room for the brightest stars. Keep the numbers.
2. Remove the stars. StarXTerminator works very well on Roman data at 0.22″ per pixel, although it isn't made for it.
3. Undo the stretch on both images. Stars = image minus starless image, linear.
4. Nebula: a second star pass against leftover spikes, then noise reduction. Leave the stars alone.
5. Look at the starless image at full size. Is there nebula in the star image, or are there stars in the nebula?

**Without star removal:** find a filter where the nebula is almost dark, and stars are not. In the Helix that was F158, and it gave a mask for free.

## 6. White balance

Work from the calibrated data, not by eye.

- **Galaxy:** make the total light of the galaxy neutral. That is the idea of the Average Spiral Galaxy reference.
- **Nebula:** measure the stars and make the typical one white, **and use that for the stars only**. On the whole picture it ruins the gas: in the Cygnus Wall the typical star was ten times fainter in F062 than in F106, so white stars pushed F062 up ten times, and all the gas turned pure blue. The nebula gets its own balance, and that part is taste.
- "White" is then the typical star of that field. Dust reddens most of them, so it isn't a star like the Sun. Script: `examples/roman-cygnus-wall/08_star_colours.py`.

## 7. Choose the palette

1. **Look at every filter in black and white.** What does each show that the others don't?
2. **Render the plain order:** shortest wavelength blue, longest red. Keep it, to compare with and to show.
3. **Compare with an image you know.** It tells you whether the familiar colours are possible at all. In Roman's F062, oxygen and hydrogen end up in one channel, so the blue centre and red ring of the Helix can't be split.
4. **Check NASA's own images.** The asset pages list which filters went into which colour. They don't list weights or stretch, so say that you matched the rest by eye.
5. **Same recipe for every pixel.** Never paint the dust or the arms by hand.

The palettes we tried are in [`palettes.py`](palettes.py):

| Palette | Red | Green | Blue | Result |
|---|---|---|---|---|
| `filter_order` | longest | middle | shortest | Antennae: natural at once. M51: yellow dust. Helix: hard blue and purple. Cygnus Wall: teal gas, green haze |
| `infrared_green` | F158 + F213 | 40% infrared, 60% F062 (in logarithms) | F062 | M51: brown dust, because there was no real green |
| `gas_and_knots` | F184 × 3 | mostly F184, some F062 | F062 | Helix: smooth gas blue, molecular knots gold. Stars get their own mix |
| `carina` | F184 + F213 | F106, without excess green | F062 | Cygnus Wall: blue gas, rusty dust. The filter order of [NASA's Carina](https://science.nasa.gov/asset/roman/carina-nebula-complex/): blue F062 + F087, green F106 + F129, red F158 + F184 + F213 |
| `gas_red` | F062 | mix | F184 + F213 | Cygnus Wall: meant to look like a normal photo, came out copper with bright blue dust. Reverses star colours |

### Dust in galaxies

- Check if two filters say the same. On M51 F213/F158 stayed between 0.89 and 1.0, while F062/F158 went from 0.23 to 0.48. That is three filters with two colours of information.
- In visible light dust takes 0.3 to 0.55 as much from green as from blue (both compared with red), and looks brown. In M51's plain order it was about 0.1, and the dust looked yellow. `examples/roman-m51/dust_green.py` calculates this.
- With a filter such as F087 or F106 for green, the blend may not be needed.
- A third channel averaged from two datasets: Rector et al., [astro-ph/0412138](https://ar5iv.labs.arxiv.org/html/astro-ph/0412138). What it costs: small differences between the two filters are lost.

## 8. Stretch and finish

- One brightness curve on a luminance, then colour as ratios. Hold the colour back where the sky dominates.
- With stars split off, the nebula can be stretched much further. Put the stars back with a screen, calmer than they were, and let bright centres go to white.
- Faint tails can be lifted with a smooth mask. Show a restrained version first.
- Decide on a small preview. Then calculate the full size with the smooth parts (masks, local contrast) at the same scale on the sky, so that both look the same.

## 9. Check at full size

- Cut pieces from all corners, the centre and the brightest stars, and look at each one.
- Bright stars with a dark or coloured ring: the centre is not filled well.
- A round glow in one filter only is not an object.
- Brighten the picture three times and look at the detector edges and the corners.

## 10. Say what you did

Every image needs one line: which filters went into which colour, and what was blended or estimated. For example: "Blue F062, green F106, red F184 + F213, less green, stars calibrated separately." Report the repairs. Credit the archive, such as NASA/STScI, and don't call it natural or true colour.
