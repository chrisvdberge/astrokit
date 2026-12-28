# Examples

From [astrokit](../README.md), made for [Owl Astro](https://owlastro.com).

Images by Christian van den Berge. The photos in this folder are not covered by the MIT licence of the code: ask before you use them elsewhere.

## Dual-band: the Jellyfish Nebula

IC 443 with a Seestar S50 and its LP filter. Two panels, 17.4 hours in frames of 30 seconds. The panels were stacked with WBPP and joined with PhotometricMosaic before these steps.

![Jellyfish without halo step, with all steps, and finished by hand](jellyfish_steps.jpg)

1. Without the halo step: the glow of Eta Geminorum covers the right side, and the sky is red and teal.
2. All steps below.
3. The version finished by hand in PixInsight. It is darker and calmer, and its frame is slightly different.

```bash
astrokit-dualband prepare mosaic.xisf --crop 11 92 1635 1728
astrokit-dualband halo dualband/starless.xisf --star 1361 647 --nebula 180 55
astrokit-dualband split dualband/starless_halo.xisf --remove-tilt
astrokit-dualband stretch dualband/Ha.xisf dualband/OIII.xisf
astrokit-dualband denoise dualband/Ha_st.xisf dualband/OIII_st.xisf
astrokit-dualband finish dualband/Ha_st_nxt.xisf dualband/OIII_st_nxt.xisf --stars dualband/stars.xisf --black 0.10 --saturation 1.6 --dark-colour 0.35 --neutral
```

With MLDenoise instead of NoiseX: add `--mldenoise 0.9` to `prepare`, skip `denoise`, and give `Ha_st.xisf` and `OIII_st.xisf` to `finish`.

What to look at: a faint trace of the halo is still visible above the star. The blue in the stars is estimated, because the filter doesn't record it separately.

## Broadband: Lupus III

A dark cloud with a small reflection nebula, from Namibia in 2017. Mono L through one telescope and colour RGB through another, 52 frames of 10 minutes each.

![Lupus III from astrokit and finished by hand](lupus3_compare.jpg)

1. astrokit with [this settings file](../examples/single_two_telescopes.toml), version `v1`: the default look.
2. The version finished by hand in PixInsight and Python. It is flatter and warmer, with more visible stars.

```bash
astrokit run .
```

What to look at: the bright strip along the top comes from the camera and is still in the astrokit version. In the other version it was removed by hand. The default look has strong contrast. For something calmer, lower `strength` and `saturation`, as in `v2` of the settings file.
