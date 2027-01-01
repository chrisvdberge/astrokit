# astrokit

**Process your astrophotos with an LLM.** Give this repo to an assistant like Claude, tell it where your stacks are, and it does the processing steps for you. You look at the results and decide what you like.

> **No generated images.** The LLM doesn't draw, paint or make up anything. It chooses settings and runs normal processing steps on your own data: removing gradients, calibrating colour, stretching, combining. You could do every step by hand in PixInsight. This only saves you the work.

What that means in practice:

- **Your data is the only source of the picture.** No image generator is used, and nothing is added from other photos. A dust map can help to fit the background, but it never goes into the image.
- **Your stacks are only read,** and every step leaves a file you can open and check.
- **Sharpening, star removal and noise reduction** use the tools many of us already have, like BlurXTerminator or MLDenoise. Those are neural networks, with the same pros and cons as when you run them yourself. You can leave the sharpening out.
- **Repairs and estimates are reported,** like covering the leftover smudge of a very bright star, or the blue in stars shot through a dual-band filter.

In the repo are the order of the steps, what to check after each one, which choices are taste, the mistakes we already made, and small tools for the measuring and the maths.

Made for **[Owl Astro](https://owlastro.com)**. The story behind it: [What it took to teach an AI to process my astrophotos](https://owlastro.com/guides/teaching-an-ai-to-process).

It starts from stacked images and covers three routes:

| Your data | Instructions |
|---|---|
| Broadband: L, R, G, B or a colour camera, one field or a mosaic | [skill/astrokit](skill/astrokit/SKILL.md) |
| Seestar with the LP filter, or another dual-band filter (H-alpha + OIII) | [skill/seestar-dual-band](skill/seestar-dual-band/SKILL.md) |
| Public space telescope data, from archive tiles to picture: joining, repairs, stars and nebula apart, palettes. Tested on four Roman objects | [skill/space-telescope](skill/space-telescope/SKILL.md) |

## How to use it

Your assistant needs to be able to read files and run commands on your computer, like Claude Code. Download the repo:

```bash
git clone https://github.com/chrisvdberge/astrokit.git
```

Then ask, for example:

> Read AGENTS.md in the astrokit folder. Then process the stacks in /path/to/my/object, one step at a time, and show me the result after each step.

With Claude Code you can install the skills once, so that it finds them by itself:

```bash
cd astrokit
ln -s "$PWD/skill/astrokit" ~/.claude/skills/astrokit
ln -s "$PWD/skill/seestar-dual-band" ~/.claude/skills/seestar-dual-band
ln -s "$PWD/skill/space-telescope" ~/.claude/skills/space-telescope
```

An LLM in a chat window can't run anything, but it can read the skills and guide you through the steps in your own software.

## Why are there commands in here too?

An LLM is good at choosing and judging, and less good at doing the same calculation twice in the same way. So the measuring and the maths are in small commands that the LLM calls: matching panels, fitting a background, splitting H-alpha and OIII, starting PixInsight.
They are helpers, not a separate program you have to learn. It can also use other tools for any step. All commands and settings: [docs/commands.md](docs/commands.md).

## Examples

Straight from the tool, without retouching afterwards. More about both, next to the versions finished by hand: [docs/examples.md](docs/examples.md).

**Dual-band:** the Jellyfish Nebula (IC 443), Seestar S50 with the LP filter, 17.4 hours in two panels.

[![Jellyfish Nebula made with astrokit-dualband](docs/jellyfish.jpg)](docs/examples.md#dual-band-the-jellyfish-nebula)

**Broadband:** the dark cloud Lupus III, mono L and colour RGB from two telescopes, 52 + 52 frames of 10 minutes.

[![Lupus III made with astrokit](docs/lupus3.jpg)](docs/examples.md#broadband-lupus-iii)

**Space telescope:** M51 by Roman, from 330 archive tiles, with a green channel blended from two filters. The picture and the reasoning are in [Real colours from an infrared telescope?](https://owlastro.com/guides/roman-filters-natural-colour), the scripts in [examples/roman-m51](examples/roman-m51/README.md).

For a nebula full of stars there is the [Cygnus Wall](examples/roman-cygnus-wall/README.md), with the stars split off and calibrated apart, and for gas and knots in their own colours the [Helix](examples/roman-helix/README.md).

## What you need

- An LLM assistant that can run commands
- [uv](https://docs.astral.sh/uv/), which installs Python and the packages by itself
- PixInsight with your own licence. For broadband colour calibration also the Gaia DR3 and DR3/SP files
- Tools for sharpening, star removal and noise. The commands use the three from RC Astro, but there are alternatives:

| Step | Built in | Without it |
|---|---|---|
| Noise | NoiseXTerminator | **MLDenoise**, part of PixInsight. Built into the dual-band route |
| Star removal | StarXTerminator | **MLStarExtraction**, a recent addition to PixInsight, or **StarNet2** |
| Sharpening | BlurXTerminator | **Skip it.** The image is softer, the rest works the same. Or try WavefrontRestore (beta) |

How to use them, and which ones haven't been tested here: [docs/tools.md](docs/tools.md).

Broadband needs internet once per object, for the Gaia stars and the dust map (NASA/IPAC IRSA). Only sky coordinates are sent. What your assistant sends to its maker is a separate matter.

**Used with Claude, on a Mac, with PixInsight.** The steps and checks come from the many images we processed that way. Other LLMs, Windows and Linux should work but are untested. Keep a copy of your stacks.

## Limits

- The stretch is made for faint dust and nebulae. Bright cores come out flat.
- The main route does L, R, G and B only. Narrowband only through the dual-band route, and no SHO.
- No distortion beyond third order, so very wide lenses may not fit.
- Several XISF compression types work; files saved with sub-blocks do not.
- A finished image still needs a human eye.

## Read more on Owl Astro

The reasons behind the instructions, with measurements and pictures:

- [Teaching an AI to process my astrophotos](https://owlastro.com/guides/teaching-an-ai-to-process): how this repo came about
- [Processing Seestar images in PixInsight](https://owlastro.com/guides/seestar-pixinsight) and [what the Seestar LP filter does](https://owlastro.com/guides/seestar-lp-filter)
- [What deconvolution is](https://owlastro.com/guides/what-is-deconvolution) and [BlurXTerminator by the numbers](https://owlastro.com/guides/blurxterminator-by-the-numbers)
- [NoiseXTerminator vs MLDenoise](https://owlastro.com/guides/noisexterminator-vs-mldenoise) and [when to reduce noise](https://owlastro.com/guides/noise-reduction-linear-or-stretched)
- [Is that gradient real?](https://owlastro.com/guides/is-that-gradient-real) and [matching the panels of a mosaic](https://owlastro.com/guides/mosaic-panel-matching)
- Space telescope data: [Real colours from an infrared telescope?](https://owlastro.com/guides/roman-filters-natural-colour), [the Antennae](https://owlastro.com/guides/antennae-with-roman), [the Helix](https://owlastro.com/guides/helix-with-roman) and [the Cygnus Wall](https://owlastro.com/guides/cygnus-wall-with-roman)
- [All guides](https://owlastro.com/guides) and the [gallery](https://owlastro.com/gallery)

## Licence

The code and instructions are MIT, see `LICENSE`. The photos in `docs/` are not: ask first. PixInsight, the RC Astro tools and the other programs named here are separate products with their own licences, and this project isn't connected to them.

The code and instructions were written by Claude, an AI model, from what came out of processing Christian van den Berge's images together.

## Credits

Gaia DR3: ESA/Gaia/DPAC. Dust map: Schlegel, Finkbeiner & Davis (1998), through the NASA/IPAC Infrared Science Archive.
The split of dual-band data uses the IMX462 numbers of the DBXtract script for PixInsight. The Foraxx palette is a public PixelMath formula.
Filter, sensor and white-reference curves are read from your own PixInsight installation and are not included here.
