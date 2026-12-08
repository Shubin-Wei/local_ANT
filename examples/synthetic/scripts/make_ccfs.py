"""Inter-station correlations of a laterally varying medium (part C of the synthetic example).

    python make_ccfs.py A_CONFIG C_DIR [--noise 0.02] [--cores 8]

A_CONFIG: the configuration of part A (layered model) after `lant cc`; its pairs, lags and band are used.  The
medium: part B's structures (basin, fault zone, buried body) in the layered model, fundamental mode only (higher
modes are part A's test).  The phase travel time of every pair is the slowness of the local phase-velocity maps
integrated along the straight line between its stations (path-average approximation, pava.py), and its correlation
is the 2-D diffuse-field correlation of that phase, J0(2 pi f T(f)) (Aki 1957; as the exact correlations of lant's
unit tests), over the band of the correlations.  Three sub-stacks, each with independent band-limited Gaussian
noise of `noise` times the largest correlation amplitude, give the jackknife.  The noise-to-correlation step is part
A's test; this part tests lant disp and lant inv on an array whose pairs differ by tens of percent.

Writes C_DIR/config.yaml (part A's settings, output in C_DIR/output), C_DIR/output/1_clean/data/stations_used.csv,
C_DIR/output/2_cc/data/stack.h5 and days/*.h5 (as lant cc writes them) and C_DIR/pairs_true.csv (the true phase and
group velocity of every pair at the frequencies of the maps).  Then lant disp, lant inv as usual.
"""

import argparse
import glob
import os
import shutil

import h5py
import numpy as np
import pava
import yaml
from scipy.special import j0

LON0, LAT0, KM = 105.0, 35.0, 111.195  # the array centre of make_waveforms.py
SUBSTACKS, SEGMENTS = 3, 1000


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("a_config")
    ap.add_argument("out")
    ap.add_argument("--noise", type=float, default=0.02)
    ap.add_argument("--cores", type=int, default=os.cpu_count())
    ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.a_config))
    adir = (
        cfg["output_dir"]
        if os.path.isabs(cfg["output_dir"])
        else os.path.join(os.path.dirname(a.a_config), cfg["output_dir"])
    )
    with h5py.File(os.path.join(adir, "2_cc", "data", "stack.h5"), "r") as h:
        meta = {k: h[k][:] for k in h if k not in ("ccf", "count")}
        attrs = dict(h.attrs)
        nlag = h["ccf"].shape[1]
    fs = float(attrs["fs"])
    kx = KM * np.cos(np.radians(LAT0))
    xy1 = np.c_[(meta["lon1"] - LON0) * kx, (meta["lat1"] - LAT0) * KM]
    xy2 = np.c_[(meta["lon2"] - LON0) * kx, (meta["lat2"] - LAT0) * KM]
    x, ds = pava.slowness_maps(a.cores)
    c, u = pava.pair_curves(xy1, xy2, pava.FREQS, x, ds)

    L = (nlag - 1) // 2
    nfft = 2 * L
    f = np.fft.rfftfreq(nfft, 1 / fs)
    lo, hi = float(attrs["fmin"]), float(attrs["fmax"])
    band = (f >= lo) & (f <= hi)
    taper = np.zeros(f.size)  # cosine over a quarter octave at both ends, as lant cc's whitening
    q = 2**0.25
    taper[band] = 1.0
    up = (f >= lo / q) & (f < lo)
    taper[up] = 0.5 - 0.5 * np.cos(np.pi * np.log(f[up] * q / lo) / np.log(q))
    dn = (f > hi) & (f <= hi * q)
    taper[dn] = 0.5 + 0.5 * np.cos(np.pi * np.log(f[dn] / hi) / np.log(q))
    use = taper > 0
    green = np.zeros((len(c), nlag), np.float32)
    for k in range(len(c)):
        T = np.interp(f[use], pava.FREQS, meta["dist_km"][k] / c[k])  # phase time of the pair (s)
        S = np.zeros(f.size)
        S[use] = j0(2 * np.pi * f[use] * T) * taper[use]
        g = np.fft.irfft(S, nfft)
        green[k] = np.r_[g[-L:], g[: L + 1]]
    rng = np.random.default_rng(a.seed)
    level = a.noise * np.abs(green).max()
    subs = np.empty((SUBSTACKS, len(c), nlag), np.float32)
    for s in range(SUBSTACKS):
        n = np.fft.rfft(rng.standard_normal((len(c), nfft)), axis=1) * taper[None, :]
        n = np.fft.irfft(n, nfft, axis=1)
        n = np.c_[n[:, -L:], n[:, : L + 1]]
        subs[s] = green + level * n / n.std()

    os.makedirs(os.path.join(a.out, "output", "2_cc", "data", "days"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "output", "1_clean", "data"), exist_ok=True)
    shutil.copy(
        os.path.join(adir, "1_clean", "data", "stations_used.csv"), os.path.join(a.out, "output", "1_clean", "data")
    )
    with h5py.File(os.path.join(a.out, "output", "2_cc", "data", "stack.h5"), "w") as h:
        h["ccf"] = subs.mean(axis=0)
        h["count"] = np.full(len(c), SUBSTACKS * SEGMENTS, np.int64)
        for k, v in meta.items():
            h[k] = v
        h.attrs.update(attrs)
    day = sorted(glob.glob(os.path.join(adir, "2_cc", "data", "days", "*.h5")))[0]
    with (
        h5py.File(day, "r") as src,
        h5py.File(os.path.join(a.out, "output", "2_cc", "data", "days", os.path.basename(day)), "w") as h,
    ):
        h["ccf"] = subs
        h["count"] = np.full((SUBSTACKS, len(c)), SEGMENTS, np.int32)
        h["pair"] = np.arange(len(c), dtype=np.int64)
        for k in src:
            if k not in ("ccf", "count", "pair"):
                h[k] = src[k][:]
        h.attrs.update(dict(src.attrs))
    cfg["output_dir"] = os.path.join(os.path.abspath(a.out), "output")
    with open(os.path.join(a.out, "config.yaml"), "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
    with open(os.path.join(a.out, "pairs_true.csv"), "w") as fh:
        fh.write("sta1,sta2,dist_km,frequency_hz,c_kms,u_kms\n")
        for k in range(len(c)):
            s1, s2 = meta["sta1"][k].decode(), meta["sta2"][k].decode()
            for i, fq in enumerate(pava.FREQS):
                fh.write("%s,%s,%.4f,%.5f,%.5f,%.5f\n" % (s1, s2, meta["dist_km"][k], fq, c[k, i], u[k, i]))
    print("written: %s (%d pairs, noise %g of the largest correlation amplitude)" % (a.out, len(c), a.noise))


if __name__ == "__main__":
    main()
