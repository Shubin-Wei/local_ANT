"""Inter-station correlations of the 3-D model (model3d.py) with the fundamental and first higher Rayleigh mode.

    python make_ccfs.py CONFIG_1D OUT [--noise 0.02]

CONFIG_1D: the configuration of the 1-D test of the same array after `lant cc`; its stations, pairs, lags, band and
sub-stack files are used.  For every pair and mode m the phase and group travel times are the phase and group slowness
of the mode's maps (maps_3d.npz) integrated along the straight line between the stations (path-average approximation,
Woodhouse & Dziewonski 1984), and the phase time between the map frequencies follows from both (pair_times); the correlation is the diffuse-field correlation sum_m w_m(f) J0(2 pi f T_m(f)) / sum_m w_m(f)
(Aki 1957), the weights w_m of the column without structures (model3d.weights).  Where the higher mode does not exist
on part of a path the pair has the fundamental mode only at that frequency.  Three sub-stacks, each with independent
band-limited Gaussian noise of `noise` times the largest correlation, give the jackknife.

Writes OUT/config.yaml (the 1-D test's settings, results in OUT/output), OUT/output/1_clean/data/stations_used.csv,
the params.yaml of part 1's 1_clean and 2_cc,
OUT/output/2_cc/data/stack.h5 and days/*.h5 as lant cc writes them, and OUT/pairs_true.csv: the true fundamental
phase and group velocity of every pair at the map frequencies in the band (path averages of the columns' phase
and group slowness).
Then lant disp as usual.
"""

import argparse
import glob
import os
import shutil

import arrays
import h5py
import model3d
import modes as M
import numpy as np
import set_config
import yaml
from numba import njit, prange
from scipy.interpolate import CubicHermiteSpline
from scipy.special import j0

SUBSTACKS, SEGMENTS = 3, 1000


@njit(cache=True, parallel=True)
def delays(a, b, x, ds):
    """Integral of ds [nf, nx, nx] along the straight segments a[k] -> b[k] (km) -> [n, nf] (s); outside the grid 0
    (the background).  NaN in ds (a mode that does not exist there) gives NaN."""
    nk, nf, n = a.shape[0], ds.shape[0], x.size
    x0, h = x[0], x[1] - x[0]
    out = np.zeros((nk, nf))
    for i in prange(nk):
        dx, dy = b[i, 0] - a[i, 0], b[i, 1] - a[i, 1]
        r = np.sqrt(dx * dx + dy * dy)
        m = int(r / (0.5 * h)) + 1
        step = r / m
        for q in range(m):
            u = (a[i, 0] + (q + 0.5) / m * dx - x0) / h
            v = (a[i, 1] + (q + 0.5) / m * dy - x0) / h
            if u < 0 or v < 0 or u >= n - 1 or v >= n - 1:
                continue
            ia, ib = int(u), int(v)
            fu, fv = u - ia, v - ib
            for k in range(nf):
                s = (1 - fu) * (1 - fv) * ds[k, ia, ib] + fu * (1 - fv) * ds[k, ia + 1, ib]
                s += (1 - fu) * fv * ds[k, ia, ib + 1] + fu * fv * ds[k, ia + 1, ib + 1]
                out[i, k] += s * step
    return out


def path_times(xy1, xy2, maps, m):
    """Phase and group times [pair, map frequency] (s) of mode m: the path integrals of the phase and group slowness
    (NaN where the mode does not exist on the path) and the distances."""
    dist = np.hypot(*(xy2 - xy1).T)
    a1, a2 = np.ascontiguousarray(xy1), np.ascontiguousarray(xy2)
    out = []
    for v, bg in ((maps["c"][m], maps["bg_c"][m]), (maps["u"][m], maps["bg_u"][m])):
        ds = np.ascontiguousarray(1.0 / v.astype(np.float64) - 1.0 / bg[:, None, None])
        out.append(dist[:, None] / bg[None, :] + delays(a1, a2, maps["x"], ds))
    return out[0], out[1], dist


def pair_times(xy1, xy2, maps, ff):
    """Phase times T [mode, pair, ff] (s; NaN where the mode does not exist on the path) and distances.  Between the
    map frequencies the phase w T is the cubic Hermite spline through w T with the group time as its slope (d(w T)/dw
    = T_group), so that the correlations have the true group times as well; the fundamental is extrapolated beyond the
    maps (the band's tapers)."""
    w, wf = 2 * np.pi * maps["freqs"], 2 * np.pi * ff
    T = np.full((maps["c"].shape[0], len(xy1), ff.size), np.nan)
    for m in range(T.shape[0]):
        tp, tg, dist = path_times(xy1, xy2, maps, m)
        for k in range(len(dist)):
            ok = np.isfinite(tp[k]) & np.isfinite(tg[k])
            if ok.sum() < 2:
                continue
            phase = CubicHermiteSpline(w[ok], w[ok] * tp[k, ok], tg[k, ok])
            use = np.ones(ff.size, bool) if m == 0 else (wf >= w[ok][0]) & (wf <= w[ok][-1])
            T[m, k, use] = phase(wf[use]) / wf[use]
    return T, dist


def taper_of(f, lo, hi):
    """1 over lo-hi, cosine over a quarter octave beyond both ends (as lant cc's whitening)."""
    q = 2**0.25
    t = ((f >= lo) & (f <= hi)).astype(float)
    up, dn = (f >= lo / q) & (f < lo), (f > hi) & (f <= hi * q)
    t[up] = 0.5 - 0.5 * np.cos(np.pi * np.log(f[up] * q / lo) / np.log(q))
    t[dn] = 0.5 + 0.5 * np.cos(np.pi * np.log(f[dn] / hi) / np.log(q))
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("config_1d")
    ap.add_argument("out")
    ap.add_argument("--noise", type=float, default=0.02)
    ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args()
    build(a.config_1d, a.out, dict(np.load(os.path.join(M.HERE, "maps_3d.npz"))), a.noise, a.seed)


def build(config_1d, out_dir, maps, noise, seed):
    """Correlations, configuration and truth of the model of maps (as in maps_3d.npz) in out_dir."""
    cfg = yaml.safe_load(open(config_1d))
    src = os.path.join(os.path.dirname(os.path.abspath(config_1d)), cfg["output_dir"])
    with h5py.File(os.path.join(src, "2_cc", "data", "stack.h5"), "r") as h:
        meta = {k: h[k][:] for k in h if k not in ("ccf", "count")}
        attrs, nlag = dict(h.attrs), h["ccf"].shape[1]
    xy1, xy2 = arrays.to_xy(meta["lon1"], meta["lat1"]), arrays.to_xy(meta["lon2"], meta["lat2"])
    lo, hi, fs = float(attrs["fmin"]), float(attrs["fmax"]), float(attrs["fs"])

    half = (nlag - 1) // 2
    f = np.fft.rfftfreq(2 * half, 1 / fs)
    taper = taper_of(f, lo, hi)
    use = taper > 0
    T, dist = pair_times(xy1, xy2, maps, f[use])
    w = np.array(
        [np.interp(f[use], maps["freqs"], wm) for wm in model3d.weights(maps["bg_c"], maps["bg_u"], maps["bg_ar"])]
    )
    ok = np.isfinite(T)
    wk = np.where(ok, w[:, None, :], 0.0)  # [mode, pair, f]
    S = np.zeros((len(dist), f.size))
    S[:, use] = (wk * j0(2 * np.pi * f[use] * np.where(ok, T, 0.0))).sum(0) / wk.sum(0) * taper[use]
    g = np.fft.irfft(S, 2 * half, axis=1)
    green = np.c_[g[:, -half:], g[:, : half + 1]]
    rng = np.random.default_rng(seed)
    level = noise * np.abs(green).max()
    subs = np.empty((SUBSTACKS, len(dist), nlag), np.float32)
    for s in range(SUBSTACKS):
        n = np.fft.irfft(np.fft.rfft(rng.standard_normal((len(dist), 2 * half)), axis=1) * taper, 2 * half, axis=1)
        subs[s] = green + level * np.c_[n[:, -half:], n[:, : half + 1]] / n.std()

    out = os.path.join(out_dir, "output")
    os.makedirs(os.path.join(out, "2_cc", "data", "days"), exist_ok=True)
    os.makedirs(os.path.join(out, "1_clean", "data"), exist_ok=True)
    shutil.copy(os.path.join(src, "1_clean", "data", "stations_used.csv"), os.path.join(out, "1_clean", "data"))
    for step in ("1_clean", "2_cc"):  # the settings and status of part 1's steps, which lant disp checks
        shutil.copy(os.path.join(src, step, "params.yaml"), os.path.join(out, step))
    day = sorted(glob.glob(os.path.join(src, "2_cc", "data", "days", "*.h5")))[0]
    with h5py.File(os.path.join(out, "2_cc", "data", "stack.h5"), "w") as h:
        h["ccf"] = subs.mean(axis=0)
        h["count"] = np.full(len(dist), SUBSTACKS * SEGMENTS, np.int64)
        for k, v in meta.items():
            if k == "days":
                h[k] = np.array([os.path.basename(day).encode()])
            elif k == "weights":
                h[k] = np.full((SUBSTACKS, len(dist)), SEGMENTS, np.float32)
            else:
                h[k] = v
        h.attrs.update(attrs)
    with (
        h5py.File(day, "r") as s_,
        h5py.File(os.path.join(out, "2_cc", "data", "days", os.path.basename(day)), "w") as h,
    ):
        h["ccf"] = subs
        h["count"] = np.full((SUBSTACKS, len(dist)), SEGMENTS, np.int32)
        h["pair"] = np.arange(len(dist), dtype=np.int64)
        for k in s_:
            if k not in ("ccf", "count", "pair"):
                h[k] = s_[k][:]
        h.attrs.update(dict(s_.attrs))
    base = os.path.dirname(os.path.abspath(config_1d))
    shutil.copy(config_1d, os.path.join(out_dir, "config.yaml"))  # the 1-D test's settings with their comments
    keep = {"data." + k: os.path.join(base, cfg["data"][k]) for k in ("raw_dir", "station_file")}
    set_config.set_values(os.path.join(out_dir, "config.yaml"), {"output_dir": "output", **keep})

    ff = (maps["freqs"] >= lo) & (maps["freqs"] <= hi)  # the truth: at the map frequencies in the band
    tp, tg, _ = path_times(xy1, xy2, maps, 0)
    times = (tp[:, ff], tg[:, ff])
    with open(os.path.join(out_dir, "pairs_true.csv"), "w") as fh:
        fh.write("sta1,sta2,dist_km,frequency_hz,c_kms,u_kms\n")
        for k in range(len(dist)):
            s1, s2 = meta["sta1"][k].decode(), meta["sta2"][k].decode()
            c_k, u_k = dist[k] / times[0][k], dist[k] / times[1][k]
            for i, fq in enumerate(maps["freqs"][ff]):
                fh.write("%s,%s,%.4f,%.5f,%.5f,%.5f\n" % (s1, s2, dist[k], fq, c_k[i], u_k[i]))
    print("written: %s (%d pairs, noise %g of the largest correlation)" % (out_dir, len(dist), noise))


if __name__ == "__main__":
    main()
