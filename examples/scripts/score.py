"""Accuracy of an example run against its known answer: the numbers of the table in docs/methods.md, section 9.

    python score.py WORK/part1/config.yaml      part 1 (layered model): the truth from modes_layered.csv
    python score.py WORK/part2/config.yaml      part 2 (structures): the truth from WORK/part2/pairs_true.csv

Only accepted values count.  Error: |measured / true - 1|; off by half a cycle: |r / c - r / c_true| f >= 1/2 (for U
with the group velocity).  The true values are interpolated in ln f to the measurement frequencies.  Classes:
  L1      the first higher mode at least as strong in the correlation as the fundamental (weights AR^2 c U,
          model3d.weights; for part 2 where the higher mode exists along the whole path);
  L4      not L1, and a premise of the method broken: for c the true c at the curve's starting frequency (the first of
          its run of tracked frequencies, where the cycle count is set) off the reference by more than
          disp.reference_error, or the true U outside the group window, |U_true / U_ref - 1| > disp.group_window;
          for U the latter only;
  within  the rest.
Part 2 also: per inverted depth node, the correlation and slope of the recovered on the true Vs perturbation (each
from the median of its depth over the nodes with data, DWS > 0), and the recovery.csv of the checkerboards.
"""

import argparse
import ast
import glob
import os
import sys

import h5py
import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def read_measurements(path):
    with h5py.File(path, "r") as h:
        m = {k: h[k][:] for k in ("freqs", "c", "reason", "u", "reason_u", "c_ref", "u_ref", "dist_km")}
        m["sta1"], m["sta2"] = h["sta1"][:].astype(str), h["sta2"][:].astype(str)
        m["reference_error"], m["group_window"] = float(h.attrs["reference_error"]), float(h.attrs["group_window"])
        m["no_data"] = (m["reason"] & ast.literal_eval(h.attrs["reasons"])["no_data"]) > 0
    m["c_ref"], m["u_ref"] = (np.broadcast_to(m[k], m["c"].shape) for k in ("c_ref", "u_ref"))
    return m


def truth_layered(m):
    """True c, U and w1/w0 [pair, frequency] of the layered model (modes_layered.csv)."""
    import modes

    tab = modes.read_table(os.path.join(HERE, "modes_layered.csv"))  # {mode: (f, c, u, ar)}
    (f0, c0, u0, a0), (f1, c1, u1, a1) = tab[0], tab[1]
    w1 = np.interp(np.log(f0), np.log(f1), a1**2 * c1 * u1, left=0.0, right=0.0)
    lf = np.log(m["freqs"])
    out = [np.interp(lf, np.log(f0), v, left=np.nan, right=np.nan) for v in (c0, u0, w1 / (a0**2 * c0 * u0))]
    return [np.broadcast_to(v, m["c"].shape) for v in out]


def truth_structures(m, work):
    """True c, U (pairs_true.csv of make_ccfs.py) and w1/w0 [pair, frequency] of the model with structures."""
    import arrays
    import make_ccfs
    import model3d

    maps = dict(np.load(os.path.join(HERE, "maps_3d.npz")))
    true = np.genfromtxt(os.path.join(work, "pairs_true.csv"), delimiter=",", names=True, dtype=None, encoding="utf-8")
    with h5py.File(os.path.join(output_dir(work), "2_cc", "data", "stack.h5"), "r") as h:
        lon1, lat1, lon2, lat2 = (h[k][:] for k in ("lon1", "lat1", "lon2", "lat2"))
        lo, hi = float(h.attrs["fmin"]), float(h.attrs["fmax"])
    ff = (maps["freqs"] >= lo) & (maps["freqs"] <= hi)
    tp1, tg1, _ = make_ccfs.path_times(arrays.to_xy(lon1, lat1), arrays.to_xy(lon2, lat2), maps, 1)
    w0, w1 = model3d.weights(maps["bg_c"], maps["bg_u"], maps["bg_ar"])[:2, ff]
    ratio = np.where(np.isfinite(tp1[:, ff]) & np.isfinite(tg1[:, ff]), w1 / w0, 0.0)  # [pair, map frequency]
    rows = {}
    for i, key in enumerate(zip(true["sta1"], true["sta2"])):
        rows.setdefault(key, []).append(i)
    lf = np.log(m["freqs"])
    out = [np.full(m["c"].shape, np.nan) for _ in range(3)]
    for q, key in enumerate(zip(m["sta1"], m["sta2"])):
        r = rows[key]
        lt = np.log(true["frequency_hz"][r])
        out[0][q] = np.interp(lf, lt, true["c_kms"][r], left=np.nan, right=np.nan)
        out[1][q] = np.interp(lf, lt, true["u_kms"][r], left=np.nan, right=np.nan)
        out[2][q] = np.interp(lf, lt, ratio[q], left=np.nan, right=np.nan)
    return out


def start_index(c, ok):
    """Per pair, the first frequency of the run of tracked frequencies (finite c) holding its accepted values."""
    k0 = np.full(len(c), -1)
    for q in np.where(ok.any(axis=1))[0]:
        k = int(np.argmax(ok[q]))
        while k > 0 and np.isfinite(c[q, k - 1]):
            k -= 1
        k0[q] = k
    return k0


def stats(err, half, mask):
    """n, median and 95 % of |error| (%), off by half a period or more (%)."""
    n = int(mask.sum())
    if n == 0:
        return n, np.nan, np.nan, np.nan
    e = 100 * err[mask]
    return n, float(np.median(e)), float(np.percentile(e, 95)), float(100 * half[mask].mean())


def dispersion(m, c_t, u_t, ratio):
    f, d = m["freqs"][None, :], m["dist_km"][:, None]
    rows = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        l1 = ratio >= 1.0
        bad_u = np.abs(u_t / m["u_ref"] - 1) > m["group_window"]
        ok_c = (m["reason"] == 0) & np.isfinite(m["c"])
        k0 = start_index(m["c"], ok_c)
        q = np.where(k0 >= 0)[0]
        bad_start = np.zeros(len(k0), bool)
        bad_start[q] = np.abs(c_t[q, k0[q]] / m["c_ref"][q, k0[q]] - 1) > m["reference_error"]
        ok_u = (m["reason_u"] == 0) & np.isfinite(m["u"])
        for key, v, t, ok, l4 in (
            ("c", m["c"], c_t, ok_c, ~l1 & (bad_start[:, None] | bad_u)),
            ("U", m["u"], u_t, ok_u, ~l1 & bad_u),
        ):
            have = ok & np.isfinite(t)
            err, half = np.abs(v / t - 1), np.abs(d / v - d / t) * f >= 0.5
            rows[key] = {
                "within": stats(err, half, have & ~l1 & ~l4),
                "L1": stats(err, half, have & l1),
                "L4": stats(err, half, have & l4),
                "all": stats(err, half, have),
            }
    return rows


def output_dir(work):
    cfg = yaml.safe_load(open(os.path.join(work, "config.yaml")))
    return os.path.join(work, cfg["output_dir"])


def inversion(out):
    """Per inverted depth: nodes with data, correlation and slope of the recovered on the true perturbation."""
    import arrays
    import model3d

    r = np.loadtxt(os.path.join(out, "4_inv", "data", "vs_model.csv"), delimiter=",", skiprows=1)
    inverted = np.loadtxt(os.path.join(out, "4_inv", "data", "dsurftomo", "DSurfTomo.inMeasure.dat"), ndmin=2)
    rows = []
    for z in np.unique(np.round(inverted[:, 2], 4)):
        m = (np.round(r[:, 2], 4) == z) & (r[:, 5] > 0)
        xy = arrays.to_xy(r[m, 0], r[m, 1])
        t = model3d.vs(xy[:, 0], xy[:, 1], z)
        x, y = 100 * (t / np.median(t) - 1), 100 * (r[m, 3] / np.median(r[m, 3]) - 1)
        ok = m.sum() > 10 and np.std(x) > 0.5  # a perturbation to recover
        rows.append(
            (z, int(m.sum()), np.corrcoef(x, y)[0, 1] if ok else np.nan, np.dot(x, y) / np.dot(x, x) if ok else np.nan)
        )
    return rows


def fmt(v, spec):
    return "-" if isinstance(v, float) and np.isnan(v) else spec % v


def ccf_bins(out, band, width, max_r=None):
    """Distance-binned empirical mean CCF (lant cc) vs. exact diffuse-field Green's function (modes_layered.csv).

    Returns (lags, bin_centres, emp [n_bin, nlag], theo [n_bin, nlag], r_pearson [n_bin]).
    """
    import make_ccfs
    import modes as M
    from scipy.signal import butter, sosfiltfilt
    from scipy.special import j0

    with h5py.File(os.path.join(out, "2_cc", "data", "stack.h5"), "r") as h:
        ccf, dist = h["ccf"][:], h["dist_km"][:]
        fs, maxlag = float(h.attrs["fs"]), float(h.attrs["maxlag"])
        fmin, fmax = float(h.attrs["fmin"]), float(h.attrs["fmax"])

    tab = M.read_table(os.path.join(HERE, "modes_layered.csv"))
    (f0, c0, u0, a0), (f1, c1, u1, a1) = tab[0], tab[1]
    half = (ccf.shape[1] - 1) // 2
    f = np.fft.rfftfreq(2 * half, 1.0 / fs)
    taper = make_ccfs.taper_of(f, fmin, fmax)
    use = taper > 0
    fu = f[use]
    c_m = np.vstack([np.interp(fu, f0, c0), np.interp(fu, f1, c1)])
    u_m = np.vstack([np.interp(fu, f0, u0), np.interp(fu, f1, u1)])
    a_m = np.vstack([np.interp(fu, f0, a0), np.interp(fu, f1, a1)])
    ok1 = (fu >= f1[0]) & (fu <= f1[-1])
    w = np.where(np.vstack([np.ones_like(fu, bool), ok1]), a_m**2 * c_m * u_m, 0.0)
    w_norm = w / w.sum(axis=0, keepdims=True)

    sos = butter(4, band, btype="band", fs=fs, output="sos")
    g_emp = sosfiltfilt(sos, ccf, axis=1)
    g_emp /= np.maximum(np.abs(g_emp).max(axis=1, keepdims=True), 1e-30)

    r_lim = float(dist.max()) if max_r is None else min(float(max_r), float(dist.max()))
    edges = np.arange(0.0, r_lim + width, width)
    lags = np.linspace(-maxlag, maxlag, ccf.shape[1])
    u_min = float(np.interp(np.linspace(band[0], band[1], 16), f0, u0).min())

    centres, emp_list, th_list, corr_list = [], [], [], []
    for i in range(edges.size - 1):
        k = (dist >= edges[i]) & (dist < edges[i + 1])
        if not k.any():
            continue
        em = g_emp[k].mean(axis=0)
        em /= max(float(np.abs(em).max()), 1e-30)
        # Average theoretical J0 spectrum over exact pair distances in this bin
        rq = dist[k][:, None]
        spec = np.zeros(f.size)
        s0 = w_norm[0] * j0(2 * np.pi * fu * rq / c_m[0])
        s1 = w_norm[1] * j0(2 * np.pi * fu * rq / c_m[1])
        spec[use] = (s0 + s1).mean(axis=0) * taper[use]
        gt = np.fft.irfft(spec, 2 * half)
        th_raw = np.r_[gt[-half:], gt[: half + 1]]
        th = sosfiltfilt(sos, th_raw)
        th /= max(float(np.abs(th).max()), 1e-30)

        rc = 0.5 * (edges[i] + edges[i + 1])
        win = np.abs(lags) <= min(maxlag, rc / u_min + 2.0 / band[0])
        r_p = float(np.corrcoef(em[win], th[win])[0, 1])
        centres.append(rc)
        emp_list.append(em)
        th_list.append(th)
        corr_list.append(r_p)

    return lags, np.array(centres), np.array(emp_list), np.array(th_list), np.array(corr_list)


def ccf_accuracy(out, max_r_hi=8.0):
    """Part 1 CCF waveform correlation vs. exact theory in 0.4-1.2 Hz and 1.5-4.5 Hz."""
    with h5py.File(os.path.join(out, "2_cc", "data", "stack.h5"), "r") as h:
        n_sta = len(set(h["sta1"][:].astype(str)) | set(h["sta2"][:].astype(str)))
    width = 0.15 if n_sta >= 90 else 0.2
    rows = []
    for band, rlim in (((0.4, 1.2), None), ((1.5, 4.5), max_r_hi)):
        _, _, _, _, r = ccf_bins(out, band, width, max_r=rlim)
        rows.append((band, len(r), float(np.median(r)), float(np.percentile(r, 25)), float(np.percentile(r, 75))))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("config", help="config.yaml of part 1 or part 2 of an example run")
    work = os.path.dirname(os.path.abspath(ap.parse_args().config))
    out = output_dir(work)
    m = read_measurements(os.path.join(out, "3_disp", "data", "measurements.h5"))
    part2 = os.path.exists(os.path.join(work, "pairs_true.csv"))
    rows = dispersion(m, *(truth_structures(m, work) if part2 else truth_layered(m)))
    print("%s (%s)" % (work, "part 2, structures" if part2 else "part 1, layered model"))
    if not part2:
        print("ccf vs theory: band_hz, bins, med_r, p25_r, p75_r")
        for (lo, hi), nb, med, p25, p75 in ccf_accuracy(out):
            print("  %g-%g Hz  %4d  %.3f  %.3f  %.3f" % (lo, hi, nb, med, p25, p75))
    print("%-3s %-7s %8s %10s %10s %12s" % ("", "class", "n", "med |e| %", "p95 |e| %", "half-cycle %"))
    for key in ("c", "U"):
        for cls, (n, med, p95, half) in rows[key].items():
            print("%-3s %-7s %8d %10s %10s %12s" % (key, cls, n, fmt(med, "%.2f"), fmt(p95, "%.2f"), fmt(half, "%.2f")))
    if part2 and os.path.exists(os.path.join(out, "4_inv", "data", "vs_model.csv")):
        print("inversion: depth_km, nodes with data, correlation, slope")
        for z, n, cc, sl in inversion(out):
            print("  %.3f %6d %7s %7s" % (z, n, fmt(cc, "%.3f"), fmt(sl, "%.3f")))
        for rec in sorted(glob.glob(os.path.join(out, "5_checker_*", "data", "recovery.csv"))):
            print("%s: depth_km, nodes with data, correlation, slope" % rec.split(os.sep)[-3])
            for z, n, cc, sl in np.loadtxt(rec, delimiter=",", skiprows=1, ndmin=2):
                print("  %.3f %6d %7s %7s" % (z, n, fmt(cc, "%.3f"), fmt(sl, "%.3f")))


if __name__ == "__main__":
    main()
