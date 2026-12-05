"""A laterally varying fundamental mode by the path-average approximation (part C of the synthetic example).

The 3-D model is the `structures` model of make_3d_data.py (the layered model with a basin, a fault zone and a
buried body) inside a square of +-L km around the array centre; outside it the layered model.  At every column of a
grid the fundamental Rayleigh phase velocity is computed with surfdisp96 (lant's port); its ratio to that of the
background column scales the fundamental mode of modes_layered.csv (CPS), so that the background is exactly part A's.
The phase travel time between two stations is the phase slowness integrated along the straight line between them
(path-average approximation, Woodhouse & Dziewonski 1984), and the group time its derivative d(w T)/dw.
"""

import os
import sys
from multiprocessing import Pool

import modes as M
import numpy as np
from numba import njit, prange

sys.path.insert(0, os.path.join(M.HERE, "..", "..", ".."))

L, DX = 4.0, 0.05  # km: the grid of the phase-velocity maps (the structures lie within it)
FREQS = np.geomspace(0.2, 22.0, 48)  # Hz: where the maps are computed (linear in f in between)
NODES = np.r_[np.arange(0.0, 0.8001, 0.02), [0.949, 0.951, 1.549, 1.551, 2.0]]  # km: the column's node depths


def _column(vs):
    from lant.inversion.start_model import phase_velocity

    return phase_velocity(NODES, vs, 1.0 / FREQS)


def slowness_maps(cores=8):
    """-> (x [n], ds [nf, n, n]): the fundamental-mode phase slowness minus that of the background (s/km) on the grid
    x by x (km from the array centre, east and north)."""
    from make_3d_data import anomaly, background

    x = np.arange(-L, L + DX / 2, DX)
    X, Y = np.meshgrid(x, x, indexing="ij")
    bg = background(NODES)
    cols = bg[None, :] * (1 + anomaly(X.ravel()[:, None], Y.ravel()[:, None], NODES[None, :]))
    uniq, inv = np.unique(np.round(cols, 5), axis=0, return_inverse=True)
    with Pool(cores) as pool:
        c = np.array(pool.map(_column, list(uniq)))
    ratio = (c / _column(bg)[None, :])[np.asarray(inv).ravel()]  # [n*n, nf]
    f0, c0 = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0][:2]
    cb = np.interp(FREQS, f0, c0)
    ds = (1.0 / ratio - 1.0) / cb[None, :]
    return x, np.ascontiguousarray(ds.T.reshape(len(FREQS), len(x), len(x)))


@njit(cache=True, parallel=True)
def delays(a, b, x, ds):
    """Integral of ds along the straight segments a[k] -> b[k] (km) -> [n, nf] (s)."""
    nk, nf, n = a.shape[0], ds.shape[0], x.size
    x0, h = x[0], x[1] - x[0]
    out = np.zeros((nk, nf))
    for i in prange(nk):
        dx, dy = b[i, 0] - a[i, 0], b[i, 1] - a[i, 1]
        r = np.sqrt(dx * dx + dy * dy)
        m = int(r / (0.5 * h)) + 1
        step = r / m
        for q in range(m):
            px = a[i, 0] + (q + 0.5) / m * dx
            py = a[i, 1] + (q + 0.5) / m * dy
            u, v = (px - x0) / h, (py - x0) / h
            if u < 0 or v < 0 or u >= n - 1 or v >= n - 1:
                continue  # outside the grid: the background, no delay
            ia, ib = int(u), int(v)
            fu, fv = u - ia, v - ib
            for k in range(nf):
                s = (
                    (1 - fu) * (1 - fv) * ds[k, ia, ib]
                    + fu * (1 - fv) * ds[k, ia + 1, ib]
                    + (1 - fu) * fv * ds[k, ia, ib + 1]
                    + fu * fv * ds[k, ia + 1, ib + 1]
                )
                out[i, k] += s * step
    return out


def pair_curves(a, b, freqs, x, ds):
    """True phase and group velocity between the stations a[k] and b[k] (km) at freqs -> (c, u) [n, nf]."""
    f0, c0 = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0][:2]
    dist = np.hypot(*(b - a).T)
    d = delays(np.ascontiguousarray(a, float), np.ascontiguousarray(b, float), x, ds)  # [n, len(FREQS)]
    ff = np.geomspace(freqs[0] / 1.1, freqs[-1] * 1.1, 2000)
    T = dist[:, None] / np.interp(ff, f0, c0)[None, :] + np.array([np.interp(ff, FREQS, r) for r in d])
    tg = T + ff[None, :] * np.gradient(T, ff, axis=1)  # d(w T)/dw
    c = np.array([np.interp(freqs, ff, dist[k] / T[k]) for k in range(len(dist))])
    u = np.array([np.interp(freqs, ff, dist[k] / tg[k]) for k in range(len(dist))])
    return c, u
