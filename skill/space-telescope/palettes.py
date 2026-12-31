"""Palettes tried on Roman data, as small functions. Every input is a 2-D array, stretched or linear as noted; every output is [3,H,W] in R, G, B.
v = visible (F062), n = near infrared (F106), i = deeper infrared (F184, or F184 + F213)."""
import numpy as np
from scipy.ndimage import gaussian_filter


def filter_order(v, n, i):
    """Longest wavelength red, shortest blue. Render this one first, always."""
    return np.stack([i, n, v])


def less_green(rgb, amount=.88):
    """Green is brought down towards the average of red and blue, only where it is higher. Teal gas turns blue, orange dust stays."""
    r, g, b = rgb; return np.stack([r, (1 - amount) * g + amount * np.minimum(g, .5 * r + .5 * b), b])


def carina(v, n, i):
    """Blue gas and rusty dust, in the filter order NASA lists for Roman's Carina image (blue F062 + F087, green F106 + F129,
    red F158 + F184 + F213). The balance is by eye: NASA's page doesn't give weights. For a starless, stretched nebula."""
    r, g, b = less_green(filter_order(v, n, i)); return np.stack([1.02 * r, .97 * g, b])


def gas_red(v, n, i):
    """F062 in red, as in a normal photo of an H II region. Came out copper-brown with bright blue dust; stars get reversed colours."""
    return np.clip(np.stack([v ** .95, .45 * v * n ** .5 + .42 * n + .13 * i - .05, .62 * i + .25 * n + .02]), 0, None)


def gas_and_knots(v, n, h, i, sigma=1.4):
    """Helix: smooth gas blue (F062), knots of molecular hydrogen gold (F184). Linear data, white balanced on the stars.
    h = F158, where the gas is almost dark and stars are not: that separates them, without star removal."""
    v, n, h, i = (np.maximum(x, 0) for x in (v, n, h, i)); s = lambda x: gaussian_filter(x, sigma)
    t = np.clip((s(h) / (np.maximum(s(v), s(i)) + .02) - .22) / .3, 0, 1); t = t * t * (3 - 2 * t); t = np.maximum(t, gaussian_filter(t, 12 / 7 * sigma))
    return np.stack([3 * i, 1.15 * i + .45 * v + .2 * n, v]) * (1 - t) + np.stack([i, .35 * i + .35 * v + .3 * n, v]) * t


def infrared_green(v, i, amount=.4):
    """M51: green estimated from the visible and the infrared filter (mixed in logarithms), so that dust lanes turn brown instead of yellow."""
    e = 1e-3; return np.stack([i, np.exp(amount * np.log(np.maximum(i, 0) + e) + (1 - amount) * np.log(np.maximum(v, 0) + e)) - e, v])
