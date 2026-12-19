"""The two parts of a synthetic example in five figures, and the workflow figure of the README.

    python chain_figures.py ARRAY CONFIG_1 CONFIG_2 OUT         ARRAY: areal | line

CONFIG_1: part 1 after `lant disp`: the layered model (velocity changing with depth only), noise records simulated
          from point sources (make_waveforms.py), then lant clean, cc, disp;
CONFIG_2: part 2 after `lant checker`: the model with a basin, a fault zone and a buried pluton (model3d.py), whose
          correlations are computed from theory (make_ccfs.py; raw records through it would need a 3-D wavefield
          simulation), then lant disp, inv and checker.  Writes into OUT:

1_setup.png          (a) the noise sources of the first hour of part 1 and the disk they are drawn from; (b) the
                     stations on the structures of part 2
2_raw_records.png    part 1, raw vertical records: one whole day, 20 s of stations along the array, amplitude spectra
3_correlations.png   the stacked correlations against distance in two bands, parts 1 and 2, with the true group
                     arrival of the layered model
4_dispersion.png     measured against true: part 1, every pair's c and U with the true curves (the same for every
                     pair); part 2, measured against true c and U of every pair and frequency
5_inversion.png      part 2: the true and the recovered Vs perturbation and the recovered 2.5 km checkerboard (lant
                     checker) with its input cells outlined (map slices; a line array: sections along the line)
workflow.png         areal only: what each step does: one station pair from its records to its dispersion curves,
                     then all pairs to the model and the checkerboard (docs/figures/workflow.png of the README)
"""

import os
import sys

import arrays
import make_waveforms as W
import matplotlib.pyplot as plt
import model3d as D
import modes as M
import numpy as np
import obspy
import score as S
import yaml
from scipy.interpolate import RegularGridInterpolator
from scipy.signal import welch

from lant.plotting.style import PERTURBATION

plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 9,
        "axes.linewidth": 0.8,
        "savefig.dpi": 300,
    }
)
BANDS = ((0.4, 1.2), (1.5, 4.5))  # Hz: the correlation panels
CHECKER_SIZE = 2.5  # km


def title(ax, letter, text):
    ax.set_title(r"$\bf{(%s)}$ %s" % (letter, text), loc="left", fontsize=9)


def load(cfg_path):
    cfg = yaml.safe_load(open(cfg_path))
    out = os.path.join(os.path.dirname(os.path.abspath(cfg_path)), cfg["output_dir"])
    d = np.genfromtxt(os.path.join(out, "3_disp", "data", "dispersion.csv"), delimiter=",", names=True, dtype=None,
                      encoding="utf-8")  # fmt: skip
    return cfg, out, d


def curves(d):
    """{(sta1, sta2): rows of d} in increasing frequency."""
    key = np.char.add(np.char.add(d["sta1"].astype(str), "|"), d["sta2"].astype(str))
    return {k: d[key == k] for k in np.unique(key)}


def log_ticks(ax, lo, hi):
    ticks = [t for t in (0.2, 0.3, 0.5, 1, 2, 5, 10, 20) if lo <= t <= hi]
    ax.set_xscale("log")
    ax.set_xticks(ticks, ["%g" % t for t in ticks])
    ax.set_xticks([], minor=True)


def fig_setup(kind, out):
    xy, names = arrays.stations(kind)
    fig, (a0, ax) = plt.subplots(1, 2, figsize=(7.4, 3.8), gridspec_kw=dict(wspace=0.32))
    src = np.vstack([W.sources(i, xy, W.SEED)[0] for i in range(int(3600 / W.CHUNK_S))])
    r3 = 3 * np.hypot(*xy.T).max()
    a0.plot(*src.T, ".", ms=1.2, color="0.55", rasterized=True)
    a0.add_patch(plt.Circle((0, 0), r3, fill=False, ls="--", lw=0.8, color="k"))
    a0.plot(*xy.T, "^", ms=2.5, mfc="C3", mec="C3")
    a0.set(xlim=(-1.08 * r3, 1.08 * r3), ylim=(-1.08 * r3, 1.08 * r3), aspect="equal", xlabel="East (km)",
           ylabel="North (km)")  # fmt: skip
    title(a0, "a", "part 1: %d noise sources of the first hour" % len(src))
    x = np.linspace(-9, 9, 401)
    X, Y = np.meshgrid(x, x)
    ax.contourf(x, x, 100 * D.anomaly(X, Y, 0.30), levels=[-35, -24, -10], colors=["#c44e52", "#f0b8b8"], alpha=0.6)
    ax.contour(x, x, 100 * D.anomaly(X, Y, 1.1), levels=[5], colors="#4c72b0", linewidths=1.0)
    ax.plot(*xy.T, "^", ms=4.5 if kind == "areal" else 3, mfc="k", mec="w", mew=0.4)
    box = dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.8)
    ax.text(-3.5, -5.4, "basin, 0–0.6 km (-30 %)", ha="center", va="top", fontsize=7.5, bbox=box)
    ax.text(4.0, -7.4, "fault zone, 0–1.8 km (-20 %)", ha="center", fontsize=7.5, bbox=box)
    ax.text(-1.2, 5.2, "buried pluton, 0.6–1.6 km (+15 %)", ha="center", fontsize=7.5, color="#4c72b0", bbox=box)
    ax.set(xlim=(-9, 9), ylim=(-9, 9), aspect="equal", xlabel="East (km)", ylabel="North (km)")
    title(ax, "b", "part 2: %d stations on the structures" % len(names))
    fig.savefig(os.path.join(out, "1_setup.png"), bbox_inches="tight")
    plt.close(fig)


def fig_raw(kind, cfg, out):
    xy, names = arrays.stations(kind)
    if kind == "areal":  # the stations nearest the line y = arrays.LINE_Y, west to east
        near = np.argsort(np.abs(xy[:, 1] - arrays.LINE_Y))[:10]
        pick = near[np.argsort(xy[near, 0])][::-1][:8][::-1]
    else:
        pick = np.linspace(0, len(names) - 1, 8).astype(int)
    st = {n: obspy.read(os.path.join(cfg["data"]["raw_dir"], "%s.mseed" % n))[0] for n in np.array(names)[pick]
          if os.path.exists(os.path.join(cfg["data"]["raw_dir"], "%s.mseed" % n))}  # fmt: skip
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.55, 1], hspace=0.45, wspace=0.28)
    ax = fig.add_subplot(gs[0, :])
    tr = max(st.values(), key=lambda t: t.stats.npts)  # a station with the whole record
    hours = tr.stats.npts / tr.stats.sampling_rate / 3600
    t = np.arange(tr.stats.npts) / tr.stats.sampling_rate / 3600
    ax.plot(t[::5], tr.data[::5], "k", lw=0.2)
    ax.set(xlim=(0, hours), xlabel="Hour (UTC)", ylabel="Counts")
    title(ax, "a", "%s: %g h of the raw vertical record" % (tr.id, round(hours)))
    ax = fig.add_subplot(gs[1, 0])
    t0 = 3600.0
    for k, (n, tr) in enumerate(st.items()):
        fs = tr.stats.sampling_rate
        seg = tr.data[int(t0 * fs) : int((t0 + 30) * fs)].astype(float)
        ax.plot(np.arange(seg.size) / fs, k + 0.45 * seg / np.abs(seg).max(), "k", lw=0.4)
    ax.set_yticks(range(len(st)), list(st))
    ax.set(xlim=(0, 30), xlabel="Time after 01:00 (s)")
    title(ax, "b", "30 s of %d stations, west to east" % len(st))
    ax = fig.add_subplot(gs[1, 1])
    for n, tr in st.items():
        f, p = welch(tr.data[: int(3600 * tr.stats.sampling_rate)].astype(float), tr.stats.sampling_rate,
                     nperseg=2048)  # fmt: skip
        ax.loglog(f[1:], np.sqrt(p[1:]), lw=0.6)
    ax.axvspan(cfg["cc"]["fmin_hz"], cfg["cc"]["fmax_hz"], color="0.9", zorder=0)
    ax.set(xlim=(0.05, 10), xlabel="Frequency (Hz)", ylabel=r"Amplitude (counts/$\sqrt{\rm Hz}$)")
    title(ax, "c", "spectra (first hour); grey: correlation band")
    fig.savefig(os.path.join(out, "2_raw_records.png"), bbox_inches="tight")
    plt.close(fig)


def fig_ccf(out_1, out_2, out, kind):
    f0, c0, u0, _ = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0]
    width = 0.15 if kind == "areal" else 0.2
    fig, axs = plt.subplots(2, 2, figsize=(7.6, 6.8), gridspec_kw=dict(hspace=0.38, wspace=0.22))
    im = None
    for i, band in enumerate(BANDS):
        ax = axs[0, i]
        lags, r, emp, _, _ = S.ccf_bins(out_1, band, width, max_r=None)
        maxdist = float(r.max() + width / 2)
        tmax = min(lags[-1], 1.15 * maxdist / np.interp(band[0], f0, u0))
        img = np.clip(emp / np.percentile(np.abs(emp[emp != 0]), 98), -1, 1)
        half = (r[1] - r[0]) / 2
        im = ax.imshow(
            img,
            extent=[lags[0], lags[-1], r[-1] + half, r[0] - half],
            aspect="auto",
            cmap="bwr",
            vmin=-1,
            vmax=1,
            interpolation="bilinear",
            rasterized=True,
        )
        for fq, ls in ((band[0], "--"), (band[1], ":")):
            u = np.interp(fq, f0, u0)
            rr = np.array([0, maxdist])
            ax.plot(rr / u, rr, "k", ls=ls, lw=0.9, label="r / U(%g Hz)" % fq)
            ax.plot(-rr / u, rr, "k", ls=ls, lw=0.9)
        ax.set(xlim=(-tmax, tmax), ylim=(0, maxdist), xlabel="Lag (s)")
        ax.xaxis.set_major_locator(plt.MaxNLocator(5, symmetric=True))
        if i == 0:
            ax.set_ylabel("Distance (km)")
        ax.legend(fontsize=7, loc="lower right", framealpha=0.85)
        title(ax, "ab"[i], "part 1 (lant cc), %g–%g Hz" % band)
    cb = fig.colorbar(im, ax=axs[0, :], fraction=0.022, pad=0.02, ticks=[-1, 0, 1])
    cb.set_label("Normalised amplitude")

    targets = (
        ([3.0, 6.0, 9.0, 12.0, 15.0] if kind == "areal" else [2.0, 5.0, 8.0, 11.0, 14.0]),
        [1.5, 3.0, 4.5, 6.0, 7.5],
    )
    for i, (band, r_lim, tlist) in enumerate(zip(BANDS, (None, 8.0), targets)):
        ax = axs[1, i]
        lags, r, emp, th, corr = S.ccf_bins(out_1, band, width, max_r=r_lim)
        tmax = min(lags[-1], 1.15 * max(tlist) / np.interp(band[0], f0, u0) + 1.5 / band[0])
        win = np.abs(lags) <= tmax
        yticks, ylabs = [], []
        for k, rt in enumerate(tlist):
            idx = int(np.argmin(np.abs(r - rt)))
            ax.plot(lags[win], k + 0.42 * emp[idx, win], "k", lw=0.85, label="lant cc" if k == 0 else None)
            ax.plot(lags[win], k + 0.42 * th[idx, win], "C3--", lw=0.85, label="theory" if k == 0 else None)
            ax.text(
                tmax * 0.97,
                k + 0.24,
                "r=%.2f" % corr[idx],
                ha="right",
                va="bottom",
                fontsize=7,
                color="0.25",
                bbox=dict(boxstyle="round,pad=0.08", fc="w", ec="none", alpha=0.8),
            )
            yticks.append(k)
            ylabs.append("%.2f" % r[idx])
        ax.set(xlim=(-tmax, tmax), ylim=(-0.55, len(tlist) - 0.15), xlabel="Lag (s)")
        ax.set_yticks(yticks, ylabs)
        if i == 0:
            ax.set_ylabel("Distance (km)")
            ax.legend(fontsize=7, loc="upper left", frameon=False, ncol=2)
        note = "r <= %g km, " % r_lim if r_lim is not None else ""
        title(ax, "cd"[i], "vs. theory, %g–%g Hz (%smed r=%.2f)" % (*band, note, float(np.median(corr))))
    fig.savefig(os.path.join(out, "3_correlations.png"), bbox_inches="tight", dpi=200)
    plt.close(fig)


def fig_dispersion(d1, d2, cfg_1, cfg_2, out, kind):
    """Measured against true: part 1 the curves of every pair over the true fundamental mode, part 2 every value
    against its true value (the accuracy numbers: score.py, methods section 9)."""
    f0, c0, u0, _ = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0]
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 7.0), gridspec_kw=dict(hspace=0.38, wspace=0.3))
    cv = curves(d1)
    for k, (col, name, true) in enumerate((("c_kms", "c", c0), ("u_kms", "U", u0))):
        ax = axs[0, k]
        n = 0
        for rows in cv.values():
            ok = np.isfinite(rows[col])
            if ok.any():
                n += 1
                ax.plot(rows["frequency_hz"][ok], rows[col][ok], color="0.45", lw=0.3, alpha=0.14)
        ax.plot(f0, true, "C3", lw=1.4, label="true (fundamental mode)")
        ax.plot([], [], color="0.45", lw=0.8, label="measured, each pair")
        f = d1["frequency_hz"]
        log_ticks(ax, f.min(), f.max())
        ax.set(xlim=(f.min() / 1.1, f.max() * 1.1), ylim=(0.6, 3.2), xlabel="Frequency (Hz)",
               ylabel="%s (km/s)" % name)  # fmt: skip
        ax.legend(fontsize=7, frameon=False, loc="upper right")
        title(ax, "ab"[k], "part 1, %s: %d pairs" % (name, n))
    tr = truth_3d(cfg_2)
    c_t, u_t = np.full(len(d2), np.nan), np.full(len(d2), np.nan)
    key = np.char.add(np.char.add(d2["sta1"].astype(str), "|"), d2["sta2"].astype(str))
    for k, rows in tr.items():
        i = key == k
        lf = np.log(d2["frequency_hz"][i])
        c_t[i] = np.interp(lf, np.log(rows["frequency_hz"]), rows["c_kms"])
        u_t[i] = np.interp(lf, np.log(rows["frequency_hz"]), rows["u_kms"])
    for k, (col, true, name) in enumerate((("c_kms", c_t, "c"), ("u_kms", u_t, "U"))):
        ax = axs[1, k]
        ok = np.isfinite(d2[col]) & np.isfinite(true)
        ax.hist2d(true[ok], d2[col][ok], bins=120, range=((0.6, 3.4), (0.6, 3.4)), cmap="Greys", cmin=1, norm="log")
        ax.plot([0.6, 3.4], [0.6, 3.4], "C3", lw=0.8)
        ax.set(aspect="equal", xlabel="True %s (km/s)" % name, ylabel="Measured %s (km/s)" % name)
        title(ax, "cd"[k], "part 2, %s: every pair and frequency" % name)
    fig.suptitle("%s array: measured against true" % kind.capitalize(), fontsize=9, y=0.95)
    fig.savefig(os.path.join(out, "4_dispersion.png"), bbox_inches="tight")
    plt.close(fig)


def truth_3d(cfg_path):
    t = np.genfromtxt(os.path.join(os.path.dirname(os.path.abspath(cfg_path)), "pairs_true.csv"), delimiter=",",
                      names=True, dtype=None, encoding="utf-8")  # fmt: skip
    return curves(t)


def model_grid(path, cols, masked=True):
    """A model table of lant (lon, lat, depth, ..., DWS in column 5) -> x, y (km from the array centre), depths and
    one [x, y, depth] array per column of cols, NaN where DWS = 0 (masked)."""
    a = np.loadtxt(path, delimiter=",", skiprows=1)
    lon, lat, dep = (np.unique(np.round(a[:, k], 6)) for k in range(3))
    i, j, k = (np.searchsorted(u, np.round(a[:, c], 6)) for c, u in enumerate((lon, lat, dep)))
    out = []
    for c in cols:
        V = np.full((len(lon), len(lat), len(dep)), np.nan)
        V[i, j, k] = np.where(a[:, 5] > 0, a[:, c], np.nan) if masked else a[:, c]
        out.append(V)
    x = arrays.to_xy(lon, np.full_like(lon, arrays.LAT0))[:, 0]
    y = arrays.to_xy(np.full_like(lat, arrays.LON0), lat)[:, 1]
    return x, y, dep, out


def fig_inversion(kind, out_2, out):
    """Part 2: true and recovered dVs (% of the depth median of the recovered model, of the layered model for the true)
    and the recovered checkerboard (lant checker; its input outlined), at the nodes with data (DWS > 0)."""
    x, y, dep, (V,) = model_grid(os.path.join(out_2, "4_inv", "data", "vs_model.csv"), [3])
    V = 100 * (V / np.nanmedian(V, axis=(0, 1)) - 1)
    ck = os.path.join(out_2, "5_checker_%gkm" % CHECKER_SIZE, "data")
    _, _, dep_c, (Cr,) = model_grid(os.path.join(ck, "model.csv"), [4])  # without the fixed half-space of V
    _, _, _, (Ct,) = model_grid(os.path.join(ck, "model.csv"), [3], masked=False)  # input, outlined everywhere
    rec = np.loadtxt(os.path.join(ck, "recovery.csv"), delimiter=",", skiprows=1)
    inv_scores = {round(z, 4): (cc, sl) for z, _, cc, sl in S.inversion(out_2)}
    clim = 5 * np.ceil(np.nanmax(np.abs(Ct)) / 5)

    def scores(k):  # one depth, or the range over the depths
        r, s = np.atleast_1d(rec[k, 2]), np.atleast_1d(rec[k, 3])
        if r.size == 1:
            return "r %.2f, slope %.2f" % (r[0], s[0])
        return "r %.2f–%.2f, slope %.2f–%.2f" % (np.nanmin(r), np.nanmax(r), np.nanmin(s), np.nanmax(s))

    if kind == "areal":
        fig = plt.figure(figsize=(9.6, 7.8))
        gs = fig.add_gridspec(3, 6, width_ratios=[1, 1, 0.05, 0.22, 1, 0.05], wspace=0.3, hspace=0.42)
        xf = np.linspace(x[0], x[-1], 200)
        Xf, Yf = np.meshgrid(xf, np.linspace(y[0], y[-1], 200))
        pts = np.c_[Xf.ravel(), Yf.ravel()]
        for r, z in enumerate((0.3, 1.0, 1.5)):
            kz = int(np.argmin(np.abs(dep - z)))
            z = float(dep[kz])
            inside = np.isfinite(RegularGridInterpolator((x, y), V[:, :, kz], method="nearest")(pts))

            def fine(A):
                v = RegularGridInterpolator((x, y), np.nan_to_num(A[:, :, kz]))(pts)
                return np.where(inside, v, np.nan).reshape(Xf.shape)

            t = np.where(inside.reshape(Xf.shape), 100 * D.anomaly(Xf, Yf, z), np.nan)
            lim = 5 * np.ceil(np.nanmax(np.abs(t)) / 5)
            panels = ((t, "true, %g km" % z, lim), (fine(V), "lant, %g km" % z, lim), (fine(Cr), None, clim))
            for c, (v, what, vl) in zip((0, 1, 4), panels):
                ax = fig.add_subplot(gs[r, c])
                im = ax.pcolormesh(xf, Yf[:, 0], v, cmap=PERTURBATION, vmin=-vl, vmax=vl, shading="gouraud",
                                   rasterized=True)  # fmt: skip
                ax.plot(*arrays.stations(kind)[0].T, "^", ms=2, mfc="none", mec="k", mew=0.4)
                ax.set(aspect="equal", xlabel="East (km)")
                if c == 0:
                    ax.set_ylabel("North (km)")
                if c == 1:
                    lvls = [lv for lv in (-5, 5) if np.nanmin(t) < lv < np.nanmax(t)]
                    if lvls:
                        ax.contour(xf, Yf[:, 0], t, levels=lvls, colors="0.25", linestyles="--", linewidths=0.6)
                    cc_z, sl_z = inv_scores[round(z, 4)]
                    ax.set_title("r %.2f, slope %.2f" % (cc_z, sl_z), loc="right", fontsize=6.8)
                if what is None:  # the checkerboard: input cells outlined
                    ct = RegularGridInterpolator((x, y), Ct[:, :, kz])(pts).reshape(Xf.shape)
                    ax.contour(xf, Yf[:, 0], np.where(inside.reshape(Xf.shape), ct, np.nan), levels=[0],
                               colors="0.35", linewidths=0.5)  # fmt: skip
                    title(ax, "abcdefghi"[3 * r + 2], "checkerboard")
                    ax.set_title(scores(kz), loc="right", fontsize=6.8)
                else:
                    title(ax, "abcdefghi"[3 * r + c], what)
                if c != 0:
                    fig.colorbar(im, cax=fig.add_subplot(gs[r, c + 1])).set_label("dVs (%)")
    else:
        fig = plt.figure(figsize=(8.0, 6.4))
        gs = fig.add_gridspec(3, 2, width_ratios=[1, 0.018], wspace=0.06, hspace=0.46)
        ky = int(np.argmin(np.abs(y - arrays.LINE_Y)))
        zmax = float(dep_c[-1])
        xf, zf = np.linspace(x[0], x[-1], 300), np.linspace(0, zmax, 150)
        Xf, Zf = np.meshgrid(xf, zf)
        pts = np.c_[Xf.ravel(), Zf.ravel()]

        def sec(A, d=dep):
            return RegularGridInterpolator((x, d), A[:, ky, :], bounds_error=False)(pts).reshape(Xf.shape)

        lant = sec(V)
        t = np.where(np.isfinite(lant), 100 * D.anomaly(Xf, np.full_like(Xf, arrays.LINE_Y), Zf), np.nan)
        lim = 5 * np.ceil(np.nanpercentile(np.abs(t), 99) / 5)
        rows = ((t, "true, along the line", lim), (lant, "lant, along the line", lim), (sec(Cr, dep_c), None, clim))
        inv_r = [cc for cc, _ in inv_scores.values() if np.isfinite(cc)]
        inv_s = [sl for _, sl in inv_scores.values() if np.isfinite(sl)]
        xy_sta, _ = arrays.stations(kind)
        for r, (v, what, vl) in enumerate(rows):
            ax = fig.add_subplot(gs[r, 0])
            im = ax.pcolormesh(xf, zf, v, cmap=PERTURBATION, vmin=-vl, vmax=vl, shading="gouraud", rasterized=True)
            ax.plot(xy_sta[:, 0], np.zeros(len(xy_sta)), "^", ms=2.2, mfc="k", mec="w", mew=0.3, clip_on=False)
            ax.set(ylim=(zmax, 0), ylabel="Depth (km)", xlabel="Distance along the line (km)" if r == 2 else "")
            if r == 1:
                ax.contour(xf, zf, t, levels=[-5], colors="0.25", linestyles="--", linewidths=0.6)
                ax.set_title(
                    "r %.2f–%.2f, slope %.2f–%.2f" % (min(inv_r), max(inv_r), min(inv_s), max(inv_s)),
                    loc="right",
                    fontsize=7.5,
                )
            if what is None:
                ax.contour(xf, zf, np.where(np.isfinite(lant), sec(Ct, dep_c), np.nan), levels=[0], colors="0.35",
                           linewidths=0.5)  # fmt: skip
                title(ax, "c", "checkerboard, along the line")
                ax.set_title(scores(slice(None)), loc="right", fontsize=7.5)
            else:
                title(ax, "ab"[r], what)
            fig.colorbar(im, cax=fig.add_subplot(gs[r, 1])).set_label("dVs (%)")
    fig.suptitle("%s array, part 2: true and recovered Vs, and a %g km checkerboard (DWS > 0)" % (kind.capitalize(), CHECKER_SIZE),
                 fontsize=9, y=0.97)  # fmt: skip
    fig.savefig(os.path.join(out, "5_inversion.png"), bbox_inches="tight")
    plt.close(fig)


def _pick_pair(out_1, d1):
    """The pair followed through the workflow: about 8 km apart, the most c and U within 3 % of the true curves of
    the layered model less those further off (a typical good pair, not a chosen failure)."""
    import h5py

    with h5py.File(os.path.join(out_1, "2_cc", "data", "stack.h5"), "r") as h:
        dist = h["dist_km"][:]
        names = np.char.add(np.char.add(h["sta1"][:].astype(str), "|"), h["sta2"][:].astype(str))
    f0, c0, u0, _ = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0]
    key = np.char.add(np.char.add(d1["sta1"].astype(str), "|"), d1["sta2"].astype(str))
    near = np.flatnonzero(np.abs(dist - 8.0) < 1.5)
    if not near.size:
        near = np.array([int(np.argmin(np.abs(dist - 8.0)))])
    score = []
    for k in near:
        rows = d1[key == names[k]]
        n = 0
        for col, true in (("c_kms", c0), ("u_kms", u0)):
            ok = np.isfinite(rows[col])
            e = np.abs(rows[col][ok] / np.interp(rows["frequency_hz"][ok], f0, true) - 1)
            n += int((e < 0.03).sum()) - int((e >= 0.03).sum())
        score.append(n)
    return int(near[int(np.argmax(score))])


def fig_workflow(kind, cfg_1, out_1, d1, out_2, out):
    """What each step does to the data: one station pair through clean, cc and disp (top row), then all pairs to the
    3-D model and its checkerboard (bottom row); the operation on every arrow."""
    import h5py
    from matplotlib.patches import FancyArrowPatch
    from scipy.ndimage import uniform_filter1d

    from lant import correlate, dispersion, signal

    k = _pick_pair(out_1, d1)
    with h5py.File(os.path.join(out_1, "2_cc", "data", "stack.h5"), "r") as h:
        a = dict(h.attrs)
        fs, dist = float(a["fs"]), float(h["dist_km"][k])
        sta = [h["sta1"][k].decode(), h["sta2"][k].decode()]
        stack = h["ccf"][k].astype(float)
        days = [d.decode() for d in h["days"][:]]
    subs_list = []
    for day in days:
        with h5py.File(os.path.join(out_1, "2_cc", "data", "days", day), "r") as h:
            subs_list.append(h["ccf"][:, k].astype(float))
    subs = np.vstack(subs_list)
    lags = (np.arange(stack.size) - stack.size // 2) / fs

    fig = plt.figure(figsize=(15.0, 6.6))
    gs = fig.add_gridspec(2, 9, width_ratios=[1, 0.6] * 4 + [1], wspace=0, hspace=0.7, left=0.06, right=0.985,
                          top=0.88, bottom=0.1)  # fmt: skip
    axs = [fig.add_subplot(gs[r, c]) for r in (0, 1) for c in (0, 2, 4, 6, 8)]
    heads = (("lant clean", "records of stations A and B"),
             ("lant cc", "a segment's spectrum"),
             ("lant cc", "correlation of A and B"),
             ("lant disp", "FTAN of the pair"),
             ("lant disp", "dispersion of the pair"),
             ("lant cc", "every pair against distance"),
             ("lant disp", "F-J spectrum of all pairs"),
             ("lant disp", "c of every pair"),
             ("lant inv", "3-D Vs model"),
             ("lant checker", "resolution"))  # fmt: skip
    for n, (ax, (cmd, what)) in enumerate(zip(axs, heads)):
        ax.set_box_aspect(1)
        ax.text(0, 1.17, "%d  %s" % (n + 1, cmd), transform=ax.transAxes, fontsize=10.5, weight="bold")
        ax.text(0, 1.05, what, transform=ax.transAxes, fontsize=8.5, color="0.3")
    fig.text(0.012, 0.69, "one station pair", rotation=90, va="center", fontsize=10, color="0.35")
    fig.text(0.012, 0.27, "all pairs", rotation=90, va="center", fontsize=10, color="0.35")

    ax = axs[0]  # 1: the raw records of A and B
    raw = [obspy.read(os.path.join(cfg_1["data"]["raw_dir"], "%s.mseed" % n.split(".")[-1]))[0] for n in sta]
    fs_raw = raw[0].stats.sampling_rate
    t0, seg_s = 3600.0, float(cfg_1["cc"]["segment_s"])
    for i, tr in enumerate(raw):
        x = tr.data[int(t0 * fs_raw) : int((t0 + 20) * fs_raw)].astype(float)
        ax.plot(np.arange(x.size) / fs_raw, i + 0.4 * x / np.abs(x).max(), "k", lw=0.4)
    ax.set(yticks=[0, 1], yticklabels=["A", "B"], xlim=(0, 20), ylim=(-0.6, 1.6), xlabel="Time (s)")

    ax = axs[1]  # 2: the spectrum of A's first segment, before and after whitening
    x = raw[0].data[int(t0 * fs_raw) : int((t0 + seg_s) * fs_raw)].astype(float)
    x = x - np.polyval(np.polyfit(np.arange(x.size), x, 1), np.arange(x.size))
    F = np.fft.rfft(x * np.hanning(x.size))
    f = np.fft.rfftfreq(x.size, 1 / fs_raw)
    b = np.flatnonzero((f >= cfg_1["cc"]["fmin_hz"]) & (f <= cfg_1["cc"]["fmax_hz"]))
    amp = np.abs(F[b])
    w = amp / np.maximum(amp, uniform_filter1d(amp, correlate.WHITEN_SMOOTH_BINS + 1, mode="nearest"))
    w *= correlate.band_taper(f, b[0], b[-1] + 1)

    def smooth(v):  # for the eye: a running mean over 1/20 of a decade
        return 10 ** uniform_filter1d(np.log10(np.maximum(v, 1e-6)), 15, mode="nearest")

    ax.loglog(f[b], smooth(amp / np.median(amp)), color="0.55", lw=0.9, label="before whitening")
    ax.loglog(f[b], smooth(w), "k", lw=0.9, label="after")
    log_ticks(ax, f[b[0]], f[b[-1]])
    ax.set(xlim=(f[b[0]], f[b[-1]]), ylim=(0.05, 20), xlabel="Frequency (Hz)", ylabel="Amplitude")
    ax.legend(fontsize=7.5, loc="lower left", frameon=False)

    ax = axs[2]  # 3: sub-stacks and the stack of the pair, in the band of panel 6 for the eye
    from scipy.signal import butter, sosfiltfilt

    f0, c0, u0, _ = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0]
    sos = butter(4, BANDS[0], "bandpass", fs=fs, output="sos")
    lim = min(float(lags[-1]), 1.15 * dist / np.interp(BANDS[0][0], f0, u0) + 3.0)
    shown = sosfiltfilt(sos, np.vstack([subs, stack]), axis=1)
    for i, sub in enumerate(shown[:-1]):
        ax.plot(lags, 0.4 * sub / np.abs(sub).max() + i, color="0.5", lw=0.5)
    ax.plot(lags, 0.6 * shown[-1] / np.abs(shown[-1]).max() + len(subs) + 0.3, "k", lw=0.8)
    ax.text(
        0.98,
        0.98,
        "%g-%g Hz" % BANDS[0],
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.5,
        bbox=dict(fc="w", ec="none", alpha=0.8, pad=0.5),
    )
    sub_h = int(round(cfg_1["cc"]["substack_hours"]))
    ax.set(xlim=(-lim, lim), ylim=(-0.6, len(subs) + 0.9), yticks=list(range(len(subs))) + [len(subs) + 0.3],
           xlabel="Lag (s)",
           yticklabels=["%d-%d h" % (sub_h * i, sub_h * (i + 1)) for i in range(len(subs))] + ["stack"])  # fmt: skip

    ax = axs[3]  # 4: FTAN of the symmetric component, with lant's filters and the measured group velocities
    mid = stack.size // 2
    sym = 0.5 * (stack[mid:] + stack[mid::-1])
    ff = np.exp(np.linspace(np.log(0.3), np.log(6.0), 80))
    alpha = dispersion.alpha_for_freqs(dist, ff, np.interp(ff, f0, c0))
    env = np.abs(signal.analytic_bank(sym[None], fs, ff, alpha)[0])
    t = np.arange(env.shape[1]) / fs
    vel = np.linspace(0.6, 3.4, 200)
    img = np.array([np.interp(dist / vel, t, e) for e in env])
    img /= img.max(axis=1, keepdims=True)
    ax.pcolormesh(ff, vel, img.T, cmap="viridis", shading="gouraud", rasterized=True)
    key = (d1["sta1"].astype(str) == sta[0]) & (d1["sta2"].astype(str) == sta[1])
    rows = d1[key]
    ax.plot(rows["frequency_hz"], rows["u_kms"], "w.", ms=3.5)
    log_ticks(ax, ff[0], ff[-1])
    ax.set(ylim=(vel[0], vel[-1]), xlabel="Frequency (Hz)", ylabel="Group velocity (km/s)")

    ax = axs[4]  # 5: the pair's c and U with their jackknife errors, against the true curves
    for col, err, name, true, colr in (("c_kms", "sigma_kms", "c", c0, "k"), ("u_kms", "u_sigma_kms", "U", u0, "C0")):
        ok = np.isfinite(rows[col])
        ax.plot(f0, true, color="C3", lw=0.9)
        ax.errorbar(rows["frequency_hz"][ok], rows[col][ok], yerr=rows[err][ok], fmt=".", ms=3, color=colr,
                    elinewidth=0.6, label="measured %s" % name)  # fmt: skip
    ax.plot([], [], color="C3", lw=0.9, label="true")
    log_ticks(ax, ff[0], ff[-1])
    ax.set(xlim=(ff[0], ff[-1]), ylim=(0.6, 3.2), xlabel="Frequency (Hz)", ylabel="Velocity (km/s)")
    ax.legend(fontsize=7.5, loc="upper right", frameon=False)

    ax = axs[5]  # 6: all correlations against distance, the pair marked
    lg, r, emp, _, _ = S.ccf_bins(out_1, BANDS[0], 0.15, max_r=None)
    tmax = min(float(lg[-1]), 1.15 * float(r[-1]) / np.interp(BANDS[0][0], f0, u0))
    img = np.clip(emp / np.percentile(np.abs(emp[emp != 0]), 98), -1, 1)
    half = (r[1] - r[0]) / 2
    ax.imshow(img, extent=[lg[0], lg[-1], r[-1] + half, r[0] - half], aspect="auto", cmap="bwr", vmin=-1, vmax=1,
              interpolation="bilinear", rasterized=True)  # fmt: skip
    ax.axhline(dist, color="k", lw=0.6, ls="--")
    ax.text(0.97 * tmax, dist + 0.3, "A-B", ha="right", va="bottom", fontsize=7.5)
    ax.set(xlim=(-tmax, tmax), ylim=(0, r[-1]), xlabel="Lag (s)", ylabel="Distance (km)")

    ax = axs[6]  # 7: F-J spectrum and the reference picked on it
    with h5py.File(os.path.join(out_1, "3_disp", "data", "fj.h5"), "r") as h:
        fj_f, fj_c, im, picks = h["freqs"][:], h["c"][:], h["image"][:], h["picks"][:]
    im = im / np.maximum(np.nanmax(im, axis=1, keepdims=True), 1e-30)
    ax.pcolormesh(fj_f, fj_c, im.T, cmap="viridis", shading="gouraud", rasterized=True)
    ax.plot(fj_f, picks, "w.", ms=3)
    log_ticks(ax, fj_f.min(), fj_f.max())
    ax.set(ylim=(fj_c[0], fj_c[-1]), xlabel="Frequency (Hz)", ylabel="c (km/s)")

    ax = axs[7]  # 8: every pair's phase velocities
    for cv in curves(d1).values():
        ok = np.isfinite(cv["c_kms"])
        ax.plot(cv["frequency_hz"][ok], cv["c_kms"][ok], color="0.3", lw=0.3, alpha=0.12)
    log_ticks(ax, d1["frequency_hz"].min(), d1["frequency_hz"].max())
    ax.set(ylim=(0.7, 3.2), xlabel="Frequency (Hz)", ylabel="c (km/s)")

    xy, _ = arrays.stations(kind)
    x, y, dep, (V,) = model_grid(os.path.join(out_2, "4_inv", "data", "vs_model.csv"), [3])
    V = 100 * (V / np.nanmedian(V, axis=(0, 1)) - 1)
    ck = os.path.join(out_2, "5_checker_%gkm" % CHECKER_SIZE, "data")
    _, _, dep_c, (Cr,) = model_grid(os.path.join(ck, "model.csv"), [4])
    for ax, A, d, lim in ((axs[8], V, dep, 20), (axs[9], Cr, dep_c, 10)):  # 9, 10: model and checkerboard
        kz = int(np.argmin(np.abs(d - 1.0)))
        m = ax.pcolormesh(x, y, A[:, :, kz].T, cmap=PERTURBATION, vmin=-lim, vmax=lim, shading="gouraud",
                          rasterized=True)  # fmt: skip
        ax.plot(*xy.T, "^", ms=1.6, mfc="none", mec="k", mew=0.3)
        ax.set(aspect="equal", xlabel="East (km)", ylabel="North (km)")
        ax.text(0.03, 0.03, "%g km" % d[kz], transform=ax.transAxes, fontsize=8, bbox=dict(fc="w", ec="none", pad=1))
        cax = ax.inset_axes([0.1, -0.33, 0.8, 0.045])
        fig.colorbar(m, cax=cax, orientation="horizontal", ticks=[-lim, -lim / 2, 0, lim / 2, lim]).set_label("dVs (%)")

    fig.canvas.draw()  # the panels with an equal aspect take their final size
    steps = ("days,\nsegments", "whiten,\ncorrelate,\nstack", "Gaussian\nfilters", "pick U, c,\njackknife\nerrors",
             None, "F-J\nspectrum", "measure\nevery pair", "ray tracing,\ndepth kernels,\ninversion",
             "synthetic\ncheckerboard")  # fmt: skip
    for n, label in enumerate(steps):
        if label is None:
            continue
        pa, pb = axs[n].get_position(), axs[n + 1].get_position()
        x0, x1 = pa.x1 + 0.008, pb.x0 - 0.04
        ym = (pa.y0 + pa.y1) / 2
        fig.add_artist(FancyArrowPatch((x0, ym), (x1, ym), transform=fig.transFigure, arrowstyle="-|>",
                                       mutation_scale=13, lw=1.4, color="0.35"))  # fmt: skip
        fig.text((x0 + x1) / 2, ym + 0.02, label, ha="center", va="bottom", fontsize=7.5, color="0.2",
                 linespacing=1.1)  # fmt: skip
    fig.savefig(os.path.join(out, "workflow.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    kind, c1, c2, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    cfg1, out1, d1 = load(c1)
    _, out2, d2 = load(c2)
    fig_setup(kind, out)
    fig_raw(kind, cfg1, out)
    fig_ccf(out1, out2, out, kind)
    fig_dispersion(d1, d2, c1, c2, out, kind)
    fig_inversion(kind, out2, out)
    if kind == "areal":
        fig_workflow(kind, cfg1, out1, d1, out2, out)


if __name__ == "__main__":
    main()
