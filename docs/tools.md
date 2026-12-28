# Sharpening, star removal and noise: which tool?

The commands call BlurXTerminator, StarXTerminator and NoiseXTerminator. None of the three is essential. Checked in December 2026; this changes fast, so look at the linked pages first.

## Noise

| Tool | Cost | Use it | Tested here |
|---|---|---|---|
| NoiseXTerminator | paid | dual-band: after the stretch. Broadband: on the linear starless images | yes |
| MLDenoise | part of PixInsight 1.9.5 and later, model file is a separate download | on linear data with the stars still in | yes, model v42 |

They come out about equal: see [NoiseXTerminator vs MLDenoise](https://owlastro.com/guides/noisexterminator-vs-mldenoise).
Model v42 skipped whole blocks of starless and stretched images. [Model v58.1](https://pixinsight.net/dev/index.php?articles/mldenoise-v58-1.37/) is newer and its makers say it also works after stretching. That one hasn't been tested here, so keep to linear data with stars, or check for untreated blocks.

## Star removal

| Tool | Cost | Good to know | Tested here |
|---|---|---|---|
| StarXTerminator | paid | | yes |
| [MLStarExtraction](https://pixinsight.net/dev/index.php?articles/mlstarextraction-v517.39/) | process of PixInsight itself, 1.9.6 build 1723 or later, model file is a separate download | for linear images. By its makers' own account it often removes small distant galaxies, and very bright stars in nebulae are its weak point | no |
| [StarNet2](https://starnetastro.com/) | free download, read its terms | PixInsight module and a command-line version. Tell it that the data is linear | no |

## Sharpening

| Option | Cost | Good to know | Tested here |
|---|---|---|---|
| BlurXTerminator | paid | | yes |
| **No sharpening** | free | the safest choice without BlurXTerminator, above all with noisy data | no |
| [WavefrontRestore](https://alphapixel.ai/wavefront-restore/) | free during the beta, paid from early 2027 | linear data, PixInsight 1.9.6 build 1723 or later, Apple Silicon or Windows. You need to sign up | no |
| Classic deconvolution (Richardson-Lucy) in PixInsight or [Siril](https://siril.readthedocs.io/en/stable/processing/deconvolution.html) | free with those programs | gives dark rings around stars without careful masks: [example](https://owlastro.com/guides/what-is-deconvolution) | only for that guide |

## Order

Always on linear data: sharpening, then MLDenoise if you use it, then star removal. NoiseXTerminator comes later.
Crop black borders first. All of these tools can go wrong next to them.

## Using another tool with the commands

The steps only exchange files. So run the other tool in its own program, save the result under the expected name, and go on with the next step.
Save as XISF, 32-bit float, still linear, same size, not rescaled. The star image must be **original minus starless**, not "unscreened".

**Broadband**, instead of `rc`. All in `astrokit_work/`; continue with `finish`:

| Start from | Save as |
|---|---|
| `L.xisf` | `L_nxt.xisf` (starless, noise reduced) and `L_stars.xisf` |
| `RGB_spcc.xisf` | `RGB_nxt.xisf` (starless, noise reduced) and `RGB_stars.xisf` |

**Dual-band**, instead of `prepare`: save `starless.xisf` and `stars.xisf`, and continue with `halo` or `split`. Instead of `denoise`: give your own files to `finish`.
