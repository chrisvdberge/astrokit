---
name: space-telescope-colour
description: Make a colour image from public space telescope data (Roman, and in the same way Hubble, JWST or Euclid), from calibrated archive tiles to a finished picture, with a colour palette chosen on purpose. Use when the user wants to process Roman, Hubble, JWST or Euclid data, asks which filter should be red, green or blue, wants a natural looking palette from infrared filters, or has yellow or olive dust lanes in a galaxy. Not for the user's own telescope data; use astrokit or seestar-dual-band there.
---

# Colour from space telescope filters

Most space telescope filters are not red, green and blue, and many are infrared. The palette is a choice. Your job is to make that choice visible, check it against something known, and write it down.

Tested on one object: M51 with Roman (F062, F158, F213). Steps, numbers and scripts: `examples/roman-m51/`. For Hubble, JWST or Euclid the reasoning is the same, but nothing was tested. The background with pictures: [Real colours from an infrared telescope?](https://owlastro.com/guides/roman-filters-natural-colour)

## 1. Look before you download

- Get the list of files first: filters, exposure time, sky coverage, sizes. Say how large the download is and ask. M51 was 330 tiles and 113 GB.
- Use the archive's own client. For MAST that is `astroquery`; plain requests were refused. Make the download resumable.
- Agree on the output scale. Binning 4 × 4 turned 47 GB of colour data into about 3 GB.
- Check one tile first: size, units, north, missing pixels, overlap.

## 2. Join the tiles

- Check the overlaps in numbers. Archive tiles can each have their own sky level.
- Look in the metadata for the sky level that was subtracted per exposure and detector. In Roman's tiles, undoing it removed most of the "gradient": the pipeline had made it, not the sky.
- Before you blame an exposure or stray light, look at the single frames. Both first guesses on M51 were wrong.

## 3. Level the background

- Mask the object, companions and tidal tails generously. Then fit as little as possible: one level per detector and a smooth surface of degree 2.
- Bright strips along detector edges need a profile per detector. Test it on a dither that wasn't used in the fit.
- Measure a faint tail before and after. If it gets weaker, the fit is eating it.
- Each filter gets its own fit. The reddest filter usually has the brightest and least even sky, so don't trust its colour in the faintest parts.

## 4. White balance

Work from the calibrated data, not by eye. For a galaxy: make the total light of the galaxy neutral. That is the idea of the Average Spiral Galaxy reference.

## 5. Choose the palette

1. **Render the plain order first:** shortest wavelength blue, longest red. Keep it, to compare with and to show.
2. **Check if two filters say the same.** Plot or print their ratio over the object, from faint to bright. On M51 F213/F158 stayed between 0.89 and 1.0, while F062/F158 went from 0.23 to 0.48. That is three filters with two colours of information.
3. **Test against something with a known look.** In galaxies: dust lanes. In visible light dust takes 0.3 to 0.55 as much from green as from blue (both compared with red), and looks brown. In the plain Roman order it is about 0.1, and the dust looks yellow. `examples/roman-m51/dust_green.py` calculates this from the dust law and from the data.
4. **If green is an infrared filter, blend it.** Red = the two infrared filters together, blue = the visible filter, green = a mix of both. On M51 40% infrared and 60% F062 (in logarithms) gave 0.52.
   - A third channel averaged from two datasets: Rector et al., [astro-ph/0412138](https://ar5iv.labs.arxiv.org/html/astro-ph/0412138).
   - NASA put F158 + F213 in red for [Abell 3128](https://science.nasa.gov/asset/roman/abell-3128/), with F106 as green. With a filter like F106 the blend may not be needed.
   - NASA also used the plain order, for Fornax A. It isn't wrong.
5. **Same recipe for every pixel.** Never paint the dust or the arms by hand.

What it costs: merging two filters loses their small differences, like the tint of some star-forming regions. Say so.

## 6. Stretch and finish

- One brightness curve on a luminance, then colour as ratios. Hold the colour back where the sky dominates.
- Let the brightness follow the visible filter a bit, so that dust is darker as well as browner.
- Faint tails can be lifted with a smooth mask. Show a restrained version first.
- Decide on a small preview. Then calculate the full size with the smooth parts (masks, local contrast) taken from that preview, so that both look the same.

## 7. Check at full size

- Black dots: dead pixels. Fill them from their neighbours and count them.
- Bright stars with a dark or coloured ring: the core has no data. Fill it from the star's own edge, not from the sky.
- A round glow in one filter only is not an object.
- Brighten the picture three times and look at the detector edges.

## 8. Say what you did

Every image needs one line: which filters went into which colour, and what was blended or estimated. For example: "Red F158 + F213, green a blend with F062, blue F062. The colour of the faintest tails is partly estimated." Credit the archive, such as NASA/STScI, and don't call it natural or true colour.
