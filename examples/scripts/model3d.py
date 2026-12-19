"""The 3-D model of the synthetic examples and the Rayleigh modes of its columns.

The layered model of models.txt with three structures in the upper 1.8 km (the depth range the data resolve, about
half the longest wavelength): a sedimentary basin (a bowl centered at (-2.8, -2.2) km, 3.0 km in radius and 0.60 km deep,
Vs 30 % lower), a dipping fault damage zone (1.0 km wide, striking N30E through (2.5, 0) km, dipping 65 degrees to the
south-east, Vs 20 % lower, down to 1.8 km) and a buried pluton (an ellipsoid 4.4 x 3.4 x 1.0 km centered at
(-1.2, 2.8, 1.1) km, Vs 15 % higher).

A column is cut into 0.05 km layers down to 2.40 km (a layer boundary of the layered model), the layered model's
layers below, adjacent equal layers merged; Vp and density from Vs by Brocher (2005), the relations lant inv assumes.
Its modes are computed with Computer Programs in Seismology (Herrmann 2013) at FREQS.
"""

import os
import sys

import modes as M
import numpy as np

sys.path.insert(0, os.path.join(M.HERE, "..", ".."))

FREQS = np.geomspace(0.12, 10.5, 64)  # Hz
# the fundamental and the first higher mode; the second is below 1 % of the fundamental (column ar of modes_layered.csv)
NMOD = 2
THIN, THIN_TO = 0.05, 2.40  # km


def background(z):
    """Vs of the layered model at depths z (km)."""
    lay = M.read_models()["layered"]
    tops = np.r_[0, np.cumsum(lay[:-1, 0])]
    return lay[np.searchsorted(tops, z, side="right") - 1, 2]


def _smooth_step(d, w):
    """1 inside (d < -w/2), 0 outside (d > w/2), a cosine in between."""
    return 0.5 * (1 - np.sin(np.pi * np.clip(d / w, -0.5, 0.5)))


def anomaly(x, y, z):
    """Relative Vs perturbation at x (east), y (north), z (depth), km from the array centre."""
    a = np.zeros(np.broadcast(x, y, z).shape)
    r = np.hypot(x + 2.8, y + 2.2) / 3.0  # sedimentary basin
    a -= 0.30 * _smooth_step(z - 0.60 * (1 - r**2), 0.08) * (r < 1)
    s = np.radians(30.0)  # dipping fault damage zone; horizontal offset from the dipping plane
    dist = (x - 2.5) * np.cos(s) - y * np.sin(s) - z / np.tan(np.radians(65.0))
    a -= 0.20 * _smooth_step(np.abs(dist) - 0.50, 0.20) * _smooth_step(z - 1.8, 0.20)
    e = np.sqrt(((x + 1.2) / 2.2) ** 2 + ((y - 2.8) / 1.7) ** 2 + ((z - 1.1) / 0.50) ** 2)  # buried pluton
    a += 0.15 * _smooth_step(e - 1.0, 0.25)
    return a


def vs(x, y, z):
    return background(z) * (1 + anomaly(x, y, z))


def column_layers(x, y):
    """Layers [thickness, Vp, Vs, rho] of the column at (x, y) km (last row: the half-space)."""
    from lant.inversion.dsurf_disp96 import brocher

    lay = M.read_models()["layered"]
    tops = np.r_[0, np.cumsum(lay[:-1, 0])]
    deep = tops >= THIN_TO
    z_top = np.r_[np.arange(0.0, THIN_TO - THIN / 2, THIN), tops[deep]]
    h = np.r_[np.full(z_top.size - deep.sum(), THIN), lay[deep, 0]]
    v = vs(x, y, z_top + 0.5 * h)  # the half-space (h = 0) at its top
    vp, rho = brocher(v)
    out = np.c_[h, vp, v, rho]
    keep = np.r_[True, np.any(out[1:, 1:] != out[:-1, 1:], axis=1)]
    keep[-1] = True
    out[keep, 0] = np.bincount(np.cumsum(keep) - 1, out[:, 0])
    return out[keep]


def column_modes(layers, cps_bin):
    """-> array [3, NMOD, FREQS]: c, U (km/s) and AR of each mode, NaN where the mode does not exist."""
    M.NMOD, M.NFREQ, M.FMIN, M.FMAX = NMOD, FREQS.size, FREQS[0], FREQS[-1]
    out = np.full((3, NMOD, FREQS.size), np.nan)
    for m, f, c, u, ar in M.cps_table(layers, cps_bin):
        out[:, int(m), int(np.argmin(np.abs(FREQS - f)))] = c, u, ar
    return out


def weights(c, u, ar):
    """Amplitude of each mode in the vertical correlations of a diffuse field of surface sources: AR^2 / (k alpha),
    k = 2 pi f / c, alpha = pi f / (Q U) (an annulus of sources at R gives |H0(kR)|^2 2 pi R ~ 4 / k, attenuation
    exp(-2 alpha R) integrates to 1 / (2 alpha); Snieder 2004, Tsai 2009): at one frequency proportional to AR^2 c U;
    0 where the mode does not exist."""
    w = ar**2 * c * u
    return np.where(np.isfinite(w), w, 0.0)
