"""Figures of step 2 (2_cc/figures):

ccf_<band>Hz.png    the stacked correlations against distance in sub-bands of the correlation band, with edges at
                    periods on the 1-2-5 sequence (... 0.5, 1, 2, 5, 10 s), all periods below SHORT_S (0.5 s) in one
                    band (a correlation band edge off the sequence runs to the next value, a piece narrower than a
                    factor 1.5 is left out; a filtered trace of a narrower period range is close to a single period):
                    named by frequency, labelled with frequencies and periods; above, an image, below,
                    wiggles (panels of equal height) of the traces averaged in distance bins as wide as the median
                    station spacing, rounded to 1-2-5 (doubled until there are at most 250 bins), each pair normalised
                    to its largest value; every bin with a pair is drawn.  Lags of each band to the shorter of
                    PERIODS periods of its lowest frequency and 1.1 x the slowest velocity's arrival at the longest
                    distance, rounded up to 1-2-5 (at most cc.maxlag_s); distances to where the slowest velocity
                    arrives at that lag (at most the longest distance), so high bands show the short offsets their
                    signal reaches.  Dashed lines: the fastest and slowest velocity of data.velocity_range_kms.
                    Surface waves appear as a moveout between them, on both sides when the noise comes from all
                    directions.
ccf_time_<pair>.png three pairs (short, middle, long path) in the middle sub-band: the stack with its signal window
                    (between the two velocities) and noise window, the sub-stacks in time order below it (a stable
                    arrival means a stable correlation; a sub-stack that differs points at a problem of a station on
                    that day or at a strong local source), and the signal-to-noise ratio of the symmetric component of
                    the stack of the first n sub-stacks.
noise_direction.png the noise directionality (Stehly et al. 2006; Yang & Ritzwoller 2008), one polar panel per
                    sub-band: the signal-to-noise ratio of each branch of each pair (lant.dispersion.branch_snr: the
                    peak between the fastest and the slowest velocity over the rms after it) at the geographic
                    azimuth the energy travels to (the positive lags travel from station 1 to station 2, azimuth
                    az_deg; the negative lags the other way, az_deg + 180), dots, and their median in 10-degree
                    sectors, line; the noise comes from the opposite azimuth.  Pairs at least disp.min_wavelengths
                    wavelengths of the fastest velocity at the band centre long (the window clear of zero lag), whose
                    signal window ends inside the lag window.  The station order does not matter: swapping the
                    stations swaps the branches and turns the azimuth by 180 degrees.
In ccf_time_*.png the lag axis ends a little after the slowest velocity reaches the pair's distance.

Redraw them from an existing 2_cc:  python -m lant.plotting.cc_figures -c config.yaml [-o folder]
"""

import argparse
import math
import os

import h5py
import numpy as np
from matplotlib.ticker import FuncFormatter, MaxNLocator
from scipy.signal import butter, sosfiltfilt

from ..dispersion import branch_snr
from ..geo import nearest_neighbour_km, nice_number
from ..signal import branches
from . import style
from .style import plt

CHUNK = 2000  # pairs read and filtered at a time
STEPS = (1.0, 2.0, 5.0)
MAX_BINS = 250
SHORT_S = 0.5  # periods below this go into one band
PERIODS = 20  # lag shown: at most this many periods of a band's lowest frequency (display choice)
SECTOR = 10.0  # degrees: azimuth sectors of the median in noise_direction.png


def bands(fmin, fmax):
    """Frequency bands (low, high) of the correlation band cut at the periods on 1-2-5 inside it, those below SHORT_S
    left out (the shortest periods in one band); pieces narrower than a factor 1.5 left out; a band too narrow to be
    cut is one band."""
    t0, t1 = 1 / fmax, 1 / fmin
    k0, k1 = math.floor(math.log10(t0)), math.ceil(math.log10(t1))
    p = [float("%.6g" % (s * 10.0**k)) for k in range(k0, k1 + 1) for s in STEPS]
    e = [t0] + sorted(v for v in p if t0 < v < t1 and v >= SHORT_S) + [t1]
    pieces = [(a, b) for a, b in zip(e[:-1], e[1:]) if b / a >= 1.5] or [(t0, t1)]
    return [(float("%.6g" % (1 / b)), float("%.6g" % (1 / a))) for a, b in reversed(pieces)]


def bin_width(spacing, dmax):
    """Distance bins: the station spacing rounded to 1-2-5, doubled (on 1-2-5) until at most MAX_BINS cover dmax."""
    w = nice_number(spacing, "nearest", STEPS)
    while dmax / w >= MAX_BINS:
        w = nice_number(2 * w, "up", STEPS)
    return w


def window(band, dmax, v_slow, maxlag):
    """Lag and distance shown for a band: PERIODS periods of its lowest frequency or 1.1 x the slowest velocity's
    arrival at dmax, whichever is shorter, rounded up to 1-2-5 (at most maxlag); the distance the slowest velocity
    covers in that lag (at most dmax)."""
    tm = min(maxlag, nice_number(min(PERIODS / band[0], 1.1 * dmax / v_slow), "up", STEPS))
    return tm, min(dmax, tm * v_slow)


def lag_window(dist, v_slow, maxlag, extra=1.1):
    """Lag shown: the slowest velocity's arrival at `dist` times `extra`, rounded up to 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6
    or 8 x 10^n."""
    t = max(extra * dist / v_slow, 1e-3)
    e = 10.0 ** math.floor(math.log10(t))
    nice = min(m * e for m in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if m * e >= t * (1 - 1e-9))
    return float(min(maxlag, nice))


def _sos(fs, band):
    lo, hi = band[0], min(band[1], 0.45 * fs)
    return butter(4, (lo, hi), btype="band", fs=fs, output="sos")


def _edges(x):
    e = np.empty(len(x) + 1)
    e[1:-1] = 0.5 * (x[:-1] + x[1:])
    e[0], e[-1] = x[0] - 0.5 * (x[1] - x[0]), x[-1] + 0.5 * (x[-1] - x[-2])
    return e


def _fmt_period(t):
    return "%g" % float("%.2g" % t)


def make(cfg, step):
    style.apply()
    dpi = int(cfg["plots"]["dpi"])
    with h5py.File(step.path("stack.h5"), "r") as h:
        fs, maxlag = float(h.attrs["fs"]), float(h.attrs["maxlag"])
        fmin, fmax = float(h.attrs["fmin"]), float(h.attrs["fmax"])
        cnt, dist, az = h["count"][:], h["dist_km"][:], h["az_deg"][:]
        idx = np.where(cnt > 0)[0]
        if idx.size < 2:
            return
        names = ["%s_%s" % (a.decode(), b.decode()) for a, b in zip(h["sta1"][:], h["sta2"][:])]
        xy = np.c_[np.r_[h["lon1"][:], h["lon2"][:]], np.r_[h["lat1"][:], h["lat2"][:]]]
        v_slow, v_fast = (float(v) for v in cfg["data"]["velocity_range_kms"])
        dmax = float(dist[idx].max())
        u = np.unique(xy, axis=0)
        spacing = float(np.median(nearest_neighbour_km(u[:, 0], u[:, 1])))
        nlag = h["ccf"].shape[1]
        lag = (np.arange(nlag) - nlag // 2) / fs
        view = {}  # band -> (lags kept, distance shown, bin edges)
        for b in bands(fmin, fmax):
            tm, dm = window(b, dmax, v_slow, maxlag)
            w = bin_width(spacing, dm)
            view[b] = (np.abs(lag) <= tm + 0.5 / fs, dm, w * np.arange(math.floor(dm / w) + 2))
            step.say(
                "  %g-%g Hz (%s-%s s): lags to %g s, distances to %.3g km, bins %g km"
                % (*b, _fmt_period(1 / b[1]), _fmt_period(1 / b[0]), tm, dm, w)
            )
        bs = list(view)
        # noise direction: pairs whose signal window is clear of zero lag and ends inside the lag window
        dlim = {
            b: (float(cfg["disp"]["min_wavelengths"]) * v_fast / math.sqrt(b[0] * b[1]), v_slow * maxlag) for b in bs
        }
        snr_az = {b: ([], []) for b in bs}
        acc = {
            b: [np.zeros((len(e) - 1, k.sum())), np.zeros(len(e) - 1), np.zeros(len(e) - 1)]
            for b, (k, _, e) in view.items()
        }
        order = idx[np.argsort(dist[idx])]
        for c0 in range(0, order.size, CHUNK):
            sel = np.sort(order[c0 : c0 + CHUNK])
            x = h["ccf"][sel].astype(np.float64)
            d = dist[sel]
            for b, (keep, dm, edges) in view.items():
                n = d <= dm
                if not n.any():
                    continue
                y = sosfiltfilt(_sos(fs, b), x[n] - x[n].mean(axis=1, keepdims=True), axis=1)[:, keep]
                y /= np.abs(y).max(axis=1, keepdims=True) + 1e-30
                i = np.digitize(d[n], edges) - 1
                a = acc[b]
                np.add.at(a[0], i, y)
                np.add.at(a[1], i, 1)
                np.add.at(a[2], i, d[n])
            for b, (d0, d1) in dlim.items():
                n = (d >= d0) & (d <= d1)
                if not n.any():
                    continue
                y = sosfiltfilt(_sos(fs, b), x[n] - x[n].mean(axis=1, keepdims=True), axis=1)
                sp, sn = branch_snr(*branches(y, fs, maxlag), d[n], fs, (v_fast, v_slow), b[0])
                snr_az[b][0].append(np.r_[az[sel][n], (az[sel][n] + 180.0) % 360.0])
                snr_az[b][1].append(np.r_[sp, sn])
    for b, (keep, dm, edges) in view.items():
        section(acc[b], edges, dm, lag[keep], b, (v_fast, v_slow), step.fig("ccf_%g-%gHz" % b), dpi)
    noise_direction(step, {b: [np.concatenate(v) if v else np.zeros(0) for v in snr_az[b]] for b in bs}, dlim, dpi)
    mid = bs[len(bs) // 2]
    q = idx[np.argsort(dist[idx])]
    best = cnt[q] >= 0.8 * cnt[q].max()  # among the pairs recorded about as long as the best ones
    picks = []
    for f in (0.25, 0.5, 0.9):
        target = dist[q][int(f * (q.size - 1))]
        cand = q[best] if best.any() else q
        p = int(cand[np.argmin(np.abs(dist[cand] - target))])
        if p not in picks:
            picks.append(p)
    for p in picks:
        try:
            sub_stacks(step, p, names[p], float(dist[p]), xy, fs, maxlag, mid, (v_fast, v_slow), dpi)
        except Exception as exc:  # a figure must not stop the step
            step.say("  figure of %s not drawn: %s" % (names[p], exc))


def section(a, edges, dm, t, band, vel, out, dpi):
    """Image (above) and wiggles (below) of the bin averages a = [sum of traces, pairs, sum of distances]."""
    ok = a[1] > 0
    avg = a[0][ok] / a[1][ok][:, None]
    avg /= np.abs(avg).max(axis=1, keepdims=True) + 1e-30
    img = np.full(a[0].shape, np.nan)
    img[ok] = avg
    dw = a[2][ok] / a[1][ok]
    h = edges[1] - edges[0]
    fig, (a1, a2) = plt.subplots(
        2, 1, figsize=(7.6, 12.0), sharex=True, gridspec_kw={"hspace": 0.04, "height_ratios": [1, 1]}
    )
    clip = np.percentile(np.abs(avg), 98)
    a1.set_facecolor("0.5")
    a1.pcolormesh(_edges(t), edges, img, cmap="gray_r", vmin=-clip, vmax=clip, shading="flat", rasterized=True)
    lw = 0.5 if ok.sum() <= 100 else 0.3
    for c, y in zip(dw, avg):
        a2.fill_between(t, c, c + y * h, where=y > 0, color="0.35", lw=0)
        a2.plot(t, c + y * h, color="k", lw=lw)
    ylim = (0, dm + h)
    for ax in (a1, a2):
        ax.set_xlim(t[0], t[-1])
        ax.set_ylim(*ylim)
        ax.set_ylabel("Distance (km)")
        for v, col in zip(vel, (style.FAST, style.SLOW)):
            for sgn in (-1, 1):
                ax.plot(sgn * np.array(ylim) / v, ylim, ls="--", c=col, lw=1.6)
    a1.text(
        0.015,
        0.03,
        "%g–%g Hz (%s–%s s)" % (*band, _fmt_period(1 / band[1]), _fmt_period(1 / band[0])),
        transform=a1.transAxes,
        ha="left",
        va="bottom",
        fontsize=16,
        fontweight="bold",
        color="k",
        bbox=dict(fc="white", ec="none", alpha=0.8, pad=2),
    )
    lines = [plt.Line2D([], [], ls="--", c=col, lw=1.6) for col in (style.FAST, style.SLOW)]
    a1.legend(  # above the image, clear of the traces
        lines,
        ["%g km/s" % v for v in vel],
        loc="lower right",
        bbox_to_anchor=(1.0, 1.0),
        ncol=2,
        fontsize=13,
        handlelength=2.2,
        borderaxespad=0.2,
    )
    a2.xaxis.set_major_locator(MaxNLocator(nbins=8, steps=[1, 2, 5, 10]))
    a2.xaxis.set_major_formatter(FuncFormatter(lambda x, _: ("%g" % x).replace("-", "\u2212")))
    a2.set_xlabel("Lag time (s)")
    style.save(fig, out, dpi)


def noise_direction(step, data, dlim, dpi):
    """Polar panels (north up, clockwise) of {band: (azimuths, SNR)}; the log names the sectors of the largest and the
    smallest median SNR, and the bands left out (no pair within their distances dlim {band: (km, km)})."""
    for b, (a, _) in data.items():
        if not a.size:
            step.say(
                "  noise direction %g-%g Hz: not drawn, no pair %.3g-%.3g km long (signal window clear of zero lag: "
                "disp.min_wavelengths wavelengths at the fastest velocity; inside cc.maxlag_s)" % (*b, *dlim[b])
            )
    have = [b for b, (a, _) in data.items() if a.size]
    if not have:
        return
    nc = min(3, len(have))
    nr = math.ceil(len(have) / nc)
    fig = plt.figure(figsize=(4.6 * nc, 4.9 * nr))
    edges = np.arange(0.0, 360.0 + SECTOR, SECTOR)
    mid = np.radians(edges[:-1] + SECTOR / 2)
    for k, b in enumerate(have):
        a, r = data[b]
        i = np.minimum((a // SECTOR).astype(int), len(mid) - 1)
        med = np.array([np.median(r[i == j]) if (i == j).any() else np.nan for j in range(len(mid))])
        ax = fig.add_subplot(nr, nc, k + 1, projection="polar")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.plot(
            np.radians(a), r, ".", ms=2.5, color="0.6", alpha=float(np.clip(300.0 / r.size, 0.05, 0.6)), rasterized=True
        )
        ax.plot(np.r_[mid, mid[:1]], np.r_[med, med[:1]], "-", color=style.RED, lw=2.2)
        ax.set_rlim(0, 1.1 * np.percentile(r, 98))
        ax.set_thetagrids(range(0, 360, 45), ["N", "45", "E", "135", "S", "225", "W", "315"])
        ax.set_rlabel_position(22.5)
        ax.tick_params(axis="y", labelsize=10)
        ax.set_title(
            "%g–%g Hz (%s–%s s), %d pairs" % (*b, _fmt_period(1 / b[1]), _fmt_period(1 / b[0]), r.size // 2),
            fontsize=13,
            pad=14,
        )
        j0, j1 = int(np.nanargmax(med)), int(np.nanargmin(med))
        step.say(
            "  noise direction %g-%g Hz: %d pairs; median SNR %.3g towards %g-%g deg (largest), %.3g towards %g-%g deg"
            % (*b, r.size // 2, med[j0], edges[j0], edges[j0 + 1], med[j1], edges[j1], edges[j1 + 1])
        )
    fig.text(
        0.5,
        0.01,
        "Azimuth the noise travels to (it comes from the opposite side); radius: SNR, line: median per %g°" % SECTOR,
        ha="center",
        va="bottom",
        fontsize=12,
    )
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    style.save(fig, step.fig("noise_direction"), dpi)


def _pair_rows(step, p):
    """Sub-stacks of pair p in time order -> (rows, segment counts, labels)."""
    rows, w, labels = [], [], []
    for f in sorted(f for f in os.listdir(step.path("days")) if f.endswith(".h5")):
        with h5py.File(step.path("days", f), "r") as h:
            gp = h["pair"][:]
            k = np.searchsorted(gp, p)
            if k >= gp.size or gp[k] != p:
                continue
            ns = h["count"].shape[0]
            for s in range(ns):
                n = h["count"][s, k]
                if n > 0:
                    rows.append(h["ccf"][s, k].astype(np.float64))
                    w.append(float(n))
                    labels.append(f[:-3] if ns == 1 else "%s %02dh" % (f[:-3], s * 24 // ns))
    return np.array(rows), np.array(w), labels


def sub_stacks(step, p, name, d, xy, fs, maxlag, band, vel, dpi):
    X, W, labels = _pair_rows(step, p)
    n = len(X)
    if n < 2:
        return
    v_fast, v_slow = vel
    lag = (np.arange(X.shape[1]) - X.shape[1] // 2) / fs
    sos = _sos(fs, band)
    filt = lambda x: sosfiltfilt(sos, x - x.mean(axis=-1, keepdims=True), axis=-1)  # noqa: E731
    cum = np.cumsum(X * W[:, None], axis=0) / np.cumsum(W)[:, None]
    XF, CF = filt(X), filt(cum)
    s0, s1 = d / v_fast, d / v_slow
    n0 = s1 + 2.0 / band[0]
    pos = lag >= 0
    sym = lambda y: 0.5 * (y[..., pos] + y[..., ::-1][..., pos])  # noqa: E731
    tp = lag[pos]
    sig, noi = (tp >= s0) & (tp <= s1), tp >= min(n0, 0.85 * maxlag)
    snr = lambda y: np.abs(y[..., sig]).max(axis=-1) / (y[..., noi].std(axis=-1) + 1e-30)  # noqa: E731
    one, acc = snr(sym(XF)), snr(sym(CF))
    tmax = lag_window(max(d, 1e-3), v_slow, maxlag, extra=1.6)
    tmax = max(tmax, min(maxlag, n0 + 2.0 / band[0]))
    m = np.abs(lag) <= tmax
    fig = plt.figure(figsize=(13.0, 7.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], height_ratios=[1, 4.0], hspace=0.05, wspace=0.24)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[1, 0], sharex=ax0)
    ax2 = fig.add_subplot(gs[:, 1])
    st = CF[-1]
    ax0.plot(lag[m], st[m] / (np.abs(st[m]).max() + 1e-30), "k-", lw=1.0)
    for sgn in (-1, 1):
        ax0.axvspan(sgn * s0, sgn * s1, color="0.8", lw=0, zorder=0)
        if n0 < tmax:
            ax0.axvspan(sgn * n0, sgn * tmax, color="#cfe3f5", lw=0, zorder=0)
    ax0.set_ylim(-1.15, 1.15)
    ax0.set_yticks([])
    ax0.tick_params(labelbottom=False)
    ax0.text(0.012, 0.92, "stack of %d" % n, transform=ax0.transAxes, ha="left", va="top", fontsize=13)
    ax0.text(
        0.988,
        0.92,
        "%s, %.2f km, %g–%g Hz" % (name.replace("_", "–"), d, *band),
        transform=ax0.transAxes,
        ha="right",
        va="top",
        fontsize=13,
    )
    R = XF[:, m] / (np.abs(XF[:, m]).max(axis=1, keepdims=True) + 1e-30)
    ax1.imshow(
        R,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-1,
        vmax=1,
        extent=(lag[m][0], lag[m][-1], n + 0.5, 0.5),
        interpolation="nearest",
        rasterized=True,
    )
    every = max(1, int(math.ceil(n / 12)))
    ax1.set_yticks(np.arange(1, n + 1)[::every])
    ax1.set_yticklabels(labels[::every], fontsize=10)
    ax1.set_xlabel("Lag time (s)")
    ax1.set_xlim(-tmax, tmax)
    ins = ax1.inset_axes([0.012, 0.015, 0.22, 0.28])
    kx = np.cos(np.radians(xy[:, 1].mean()))
    u = np.unique(np.round(xy, 6), axis=0)
    ins.plot(u[:, 0], u[:, 1], ".", ms=2, color="0.55")
    half = len(xy) // 2
    p1, p2 = xy[p], xy[half + p]
    ins.plot(*zip(p1, p2), "-", color=style.RED, lw=1.3)
    ins.plot(*zip(p1, p2), "^", ms=7, mfc=style.RED, mec="k", mew=0.5)
    ins.set_aspect(1 / kx, adjustable="datalim")
    ins.set_xticks([])
    ins.set_yticks([])
    k = np.arange(1, n + 1)
    ax2.loglog(k, one, ".", ms=5, color="0.5", alpha=0.5, label="single sub-stack")
    ax2.loglog(k, acc, "-", lw=2.4, color=style.RED, label="stack of the first n")
    ax2.set_xlim(0.8, n * 1.25)
    ax2.set_xlabel("Number of sub-stacks n")
    ax2.set_ylabel("SNR of the symmetric component")
    ax2.grid(which="major", alpha=0.3, lw=0.6)
    style.plain_log(ax2.xaxis)
    style.plain_log(ax2.yaxis)
    ax2.legend(loc="upper left")
    style.save(fig, step.fig("ccf_time_" + name), dpi)


def main(argv=None):
    """Redraw the figures of an existing 2_cc (into 2_cc/figures, or the folder given)."""
    from .. import config
    from ..step import Step

    p = argparse.ArgumentParser(prog="python -m lant.plotting.cc_figures", description=main.__doc__)
    p.add_argument("-c", "--config", required=True)
    p.add_argument("-o", "--out", help="folder of the figures (default: 2_cc/figures)")
    a = p.parse_args(argv)
    cfg = config.load(a.config)
    step = Step(cfg, "2_cc", [])
    if a.out:
        step.figures = os.path.abspath(a.out)
    os.makedirs(step.figures, exist_ok=True)
    for name in os.listdir(step.figures):  # band names may differ from the earlier drawing
        if name.startswith("ccf_") and name.endswith(".png"):
            os.remove(os.path.join(step.figures, name))
    make(cfg, step)


if __name__ == "__main__":
    main()
