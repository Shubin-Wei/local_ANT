"""The two parts of a synthetic example in five figures.

    python chain_figures.py ARRAY CONFIG_1 CONFIG_2 OUT         ARRAY: areal | line

CONFIG_1: part 1 after `lant disp`: the layered model (velocity changing with depth only), noise records simulated
          from point sources (make_waveforms.py), then lant clean, cc, disp;
CONFIG_2: part 2 after `lant checker`: the model with a basin, a fault zone and a buried body (model3d.py), whose
          correlations are computed from theory (make_ccfs.py; raw records through it would need a 3-D wavefield
          simulation), then lant disp, inv and checker.  Writes into OUT:

1_setup.png          (a) the noise sources of the first hour of part 1 and the disk they are drawn from; (b) the
                     stations on the structures of part 2
2_raw_records.png    part 1, raw vertical records: one whole day, 20 s of stations along the array, amplitude spectra
3_correlations.png   the stacked correlations against distance in two bands, parts 1 and 2, with the true group
                     arrival of the layered model
4_dispersion.png     measured against true: part 1, every pair's c and U with the true curves (the same for every
                     pair); part 2, measured against true c and U of every pair and frequency
5_inversion.png      part 2: the true and the recovered Vs perturbation and the recovered 1 km checkerboard (lant
                     checker) with its input cells outlined (map slices; a line array: sections along the line)
"""

import os
import sys

import arrays
import h5py
import make_waveforms as W
import matplotlib.pyplot as plt
import model3d as D
import modes as M
import numpy as np
import obspy
import yaml
from scipy.interpolate import RegularGridInterpolator
from scipy.signal import butter, sosfiltfilt, welch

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
BANDS = ((1.0, 3.0), (4.0, 12.0))  # Hz: the correlation panels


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
    ticks = [t for t in (0.5, 1, 2, 5, 10, 20) if lo <= t <= hi]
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
    x = np.linspace(-4, 4, 401)
    X, Y = np.meshgrid(x, x)
    ax.contourf(x, x, 100 * D.anomaly(X, Y, 0.06), levels=[-35, -20, -5], colors=["#c44e52", "#f0b8b8"], alpha=0.6)
    ax.contour(x, x, 100 * D.anomaly(X, Y, 0.35), levels=[5], colors="#4c72b0", linewidths=1.0)
    ax.plot(*xy.T, "^", ms=4.5 if kind == "areal" else 3, mfc="k", mec="w", mew=0.4)
    box = dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.8)
    ax.text(-1.0, -2.3, "basin (-30 %)", ha="center", va="top", fontsize=7.5, bbox=box)
    ax.text(-0.75, -3.6, "fault zone (-15 %)", ha="left", fontsize=7.5, bbox=box)
    ax.text(1.2, 3.05, "buried body, 0.35 km (+10 %)", ha="center", fontsize=7.5, color="#4c72b0", bbox=box)
    ax.set(xlim=(-4, 4), ylim=(-4, 4), aspect="equal", xlabel="East (km)", ylabel="North (km)")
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
    tr = max(st.values(), key=lambda t: t.stats.npts)  # a station with the whole day
    t = np.arange(tr.stats.npts) / tr.stats.sampling_rate / 3600
    ax.plot(t[::10], tr.data[::10], "k", lw=0.2)
    ax.set(xlim=(0, 24), xlabel="Hour (UTC)", ylabel="Counts")
    title(ax, "a", "%s: one day of the raw vertical record" % tr.id)
    ax = fig.add_subplot(gs[1, 0])
    t0 = 3600.0
    for k, (n, tr) in enumerate(st.items()):
        fs = tr.stats.sampling_rate
        seg = tr.data[int(t0 * fs) : int((t0 + 20) * fs)].astype(float)
        ax.plot(np.arange(seg.size) / fs, k + 0.45 * seg / np.abs(seg).max(), "k", lw=0.4)
    ax.set_yticks(range(len(st)), list(st))
    ax.set(xlim=(0, 20), xlabel="Time after 01:00 (s)")
    title(ax, "b", "20 s of %d stations, west to east" % len(st))
    ax = fig.add_subplot(gs[1, 1])
    for n, tr in st.items():
        f, p = welch(tr.data[: int(3600 * tr.stats.sampling_rate)].astype(float), tr.stats.sampling_rate,
                     nperseg=4096)  # fmt: skip
        ax.loglog(f[1:], np.sqrt(p[1:]), lw=0.6)
    ax.axvspan(cfg["cc"]["fmin_hz"], cfg["cc"]["fmax_hz"], color="0.9", zorder=0)
    ax.set(xlim=(0.1, 25), xlabel="Frequency (Hz)", ylabel=r"Amplitude (counts/$\sqrt{\rm Hz}$)")
    title(ax, "c", "spectra (first hour); grey: correlation band")
    fig.savefig(os.path.join(out, "2_raw_records.png"), bbox_inches="tight")
    plt.close(fig)


def section(path, band, maxdist, width):
    """Correlations filtered in band, normalized, averaged in distance bins of width km -> lags, bin centres, image."""
    with h5py.File(path, "r") as h:
        ccf, dist, fs, maxlag = h["ccf"][:], h["dist_km"][:], h.attrs["fs"], h.attrs["maxlag"]
    sos = butter(4, band, btype="band", fs=fs, output="sos")
    g = sosfiltfilt(sos, ccf, axis=1)
    g /= np.abs(g).max(axis=1, keepdims=True)
    edges = np.arange(0, maxdist + width, width)
    img = np.full((edges.size - 1, g.shape[1]), np.nan)
    for i in range(edges.size - 1):
        k = (dist >= edges[i]) & (dist < edges[i + 1])
        if k.any():
            img[i] = g[k].mean(0)
            img[i] /= np.abs(img[i]).max()
    return np.linspace(-maxlag, maxlag, g.shape[1]), 0.5 * (edges[1:] + edges[:-1]), img


def fig_ccf(out_1, out_2, out, kind):
    f0, c0, u0, _ = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))[0]
    with h5py.File(os.path.join(out_1, "2_cc", "data", "stack.h5"), "r") as h:
        maxdist = h["dist_km"][:].max()
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.6), sharey=True, gridspec_kw=dict(hspace=0.35, wspace=0.08))
    for j, (src, what) in enumerate(((out_1, "part 1, from the records"), (out_2, "part 2, from theory"))):
        for i, band in enumerate(BANDS):
            ax = axs[i, j]
            lag, r, img = section(
                os.path.join(src, "2_cc", "data", "stack.h5"), band, maxdist, 0.05 if kind == "areal" else 0.1
            )
            tmax = min(lag[-1], 1.15 * maxdist / np.interp(band[0], f0, u0))
            img = np.nan_to_num(img)
            img = np.clip(img / np.percentile(np.abs(img[img != 0]), 98), -1, 1)
            half = (r[1] - r[0]) / 2
            im = ax.imshow(img, extent=[lag[0], lag[-1], r[-1] + half, r[0] - half], aspect="auto", cmap="bwr",
                           vmin=-1, vmax=1, interpolation="bilinear", rasterized=True)  # fmt: skip
            for fq, ls in ((band[0], "--"), (band[1], ":")):
                u = np.interp(fq, f0, u0)
                rr = np.array([0, maxdist])
                ax.plot(rr / u, rr, "k", ls=ls, lw=0.9, label="r / U(%g Hz)" % fq)
                ax.plot(-rr / u, rr, "k", ls=ls, lw=0.9)
            ax.set(xlim=(-tmax, tmax), ylim=(maxdist, 0))
            ax.xaxis.set_major_locator(plt.MaxNLocator(5, symmetric=True))
            ax.invert_yaxis()
            if j == 0:
                ax.set_ylabel("Distance (km)")
            if i == 1:
                ax.set_xlabel("Lag (s)")
            if i == 0 and j == 0:
                ax.legend(fontsize=7, loc="lower right", framealpha=0.8)
            title(ax, "abcd"[2 * i + j], "%s, %g–%g Hz" % (what, *band))
    cb = fig.colorbar(im, ax=axs, fraction=0.025, pad=0.02, ticks=[-1, 0, 1])
    cb.set_label("Normalised amplitude")
    fig.text(0.45, 0.005, "black: true group arrival of the layered model at the band edges", ha="center", fontsize=8)
    fig.savefig(os.path.join(out, "3_correlations.png"), bbox_inches="tight", dpi=200)  # images: 200 dpi keep it small
    plt.close(fig)


def fig_dispersion(d1, d2, cfg_2, out, kind):
    tab = M.read_table(os.path.join(M.HERE, "modes_layered.csv"))
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.0), gridspec_kw=dict(hspace=0.38, wspace=0.3))
    cv = curves(d1)
    for k, (col, name, ti) in enumerate((("c_kms", "c", 1), ("u_kms", "U", 2))):
        ax = axs[0, k]
        n = 0
        for rows in cv.values():
            ok = np.isfinite(rows[col])
            if ok.any():
                n += 1
                ax.plot(rows["frequency_hz"][ok], rows[col][ok], color="0.35", lw=0.3, alpha=0.15)
        for m, ls in ((0, "-"), (1, "--")):
            ax.plot(tab[m][0], tab[m][ti], "C3", ls=ls, lw=1.3, label="true, %s" % ("fundamental", "1st higher")[m])
        f = d1["frequency_hz"]
        log_ticks(ax, f.min(), f.max())
        ax.set(xlim=(f.min() / 1.1, f.max() * 1.1), ylim=(0.6, 3.2), xlabel="Frequency (Hz)",
               ylabel="%s (km/s)" % name)  # fmt: skip
        ax.plot([], [], color="0.35", lw=0.8, label="measured, each pair")
        ax.legend(fontsize=7, frameon=False)
        title(ax, "ab"[k], "part 1, %s: %d pairs, %d values" % (name, n, np.isfinite(d1[col]).sum()))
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
        ax.hist2d(true[ok], d2[col][ok], bins=120, range=((0.6, 3.2), (0.6, 3.2)), cmap="Greys", cmin=1, norm="log")
        ax.plot([0.6, 3.2], [0.6, 3.2], "C3", lw=0.8)
        ax.set(aspect="equal", xlabel="True %s (km/s)" % name, ylabel="Measured %s (km/s)" % name)
        title(ax, "cd"[k], "part 2, %s of every pair and frequency (%d values)" % (name, ok.sum()))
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
    and the recovered 1 km checkerboard (lant checker; its input outlined), at the nodes with data (DWS > 0)."""
    x, y, dep, (V,) = model_grid(os.path.join(out_2, "4_inv", "data", "vs_model.csv"), [3])
    V = 100 * (V / np.nanmedian(V, axis=(0, 1)) - 1)
    ck = os.path.join(out_2, "5_checker_1km", "data")
    _, _, dep_c, (Cr,) = model_grid(os.path.join(ck, "model.csv"), [4])  # without the fixed half-space of V
    _, _, _, (Ct,) = model_grid(os.path.join(ck, "model.csv"), [3], masked=False)  # input, outlined everywhere
    rec = np.loadtxt(os.path.join(ck, "recovery.csv"), delimiter=",", skiprows=1)
    clim = 5 * np.ceil(np.nanmax(np.abs(Ct)) / 5)

    def scores(k):  # one depth, or the range over the depths
        r, s = np.atleast_1d(rec[k, 2]), np.atleast_1d(rec[k, 3])
        if r.size == 1:
            return "r %.2f, slope %.2f" % (r[0], s[0])
        return "r %.2f–%.2f, slope %.2f–%.2f" % (np.nanmin(r), np.nanmax(r), np.nanmin(s), np.nanmax(s))

    if kind == "areal":
        fig = plt.figure(figsize=(9.6, 5.4))
        gs = fig.add_gridspec(2, 6, width_ratios=[1, 1, 0.05, 0.22, 1, 0.05], wspace=0.3, hspace=0.42)
        xf = np.linspace(x[0], x[-1], 200)
        Xf, Yf = np.meshgrid(xf, np.linspace(y[0], y[-1], 200))
        pts = np.c_[Xf.ravel(), Yf.ravel()]
        for r, z in enumerate((0.06, 0.35)):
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
                if what is None:  # the checkerboard: input cells outlined
                    ct = RegularGridInterpolator((x, y), Ct[:, :, kz])(pts).reshape(Xf.shape)
                    ax.contour(xf, Yf[:, 0], np.where(inside.reshape(Xf.shape), ct, np.nan), levels=[0],
                               colors="0.35", linewidths=0.5)  # fmt: skip
                    title(ax, "abcdef"[3 * r + 2], "checkerboard")
                    ax.set_title(scores(kz), loc="right", fontsize=7.5)
                else:
                    title(ax, "abcdef"[3 * r + c], what)
                if c != 0:
                    fig.colorbar(im, cax=fig.add_subplot(gs[r, c + 1])).set_label("dVs (%)")
    else:
        fig = plt.figure(figsize=(8.0, 7.2))
        gs = fig.add_gridspec(3, 2, width_ratios=[1, 0.018], wspace=0.06, hspace=0.45)
        ky = int(np.argmin(np.abs(y - arrays.LINE_Y)))
        xf, zf = np.linspace(x[0], x[-1], 300), np.linspace(0, dep[-1], 150)
        Xf, Zf = np.meshgrid(xf, zf)
        pts = np.c_[Xf.ravel(), Zf.ravel()]

        def sec(A, d=dep):
            return RegularGridInterpolator((x, d), A[:, ky, :], bounds_error=False)(pts).reshape(Xf.shape)

        lant = sec(V)
        t = np.where(np.isfinite(lant), 100 * D.anomaly(Xf, np.full_like(Xf, arrays.LINE_Y), Zf), np.nan)
        lim = 5 * np.ceil(np.nanpercentile(np.abs(t), 99) / 5)
        rows = ((t, "true, along the line", lim), (lant, "lant, along the line", lim), (sec(Cr, dep_c), None, clim))
        for r, (v, what, vl) in enumerate(rows):
            ax = fig.add_subplot(gs[r, 0])
            im = ax.pcolormesh(xf, zf, v, cmap=PERTURBATION, vmin=-vl, vmax=vl, shading="gouraud", rasterized=True)
            ax.set(ylim=(dep[-1], 0), ylabel="Depth (km)", xlabel="Distance along the line (km)" if r == 2 else "")
            if what is None:
                ax.contour(xf, zf, np.where(np.isfinite(lant), sec(Ct, dep_c), np.nan), levels=[0], colors="0.35",
                           linewidths=0.5)  # fmt: skip
                title(ax, "c", "checkerboard, along the line")
                ax.set_title(scores(slice(None)), loc="right", fontsize=7.5)
            else:
                title(ax, "ab"[r], what)
            fig.colorbar(im, cax=fig.add_subplot(gs[r, 1])).set_label("dVs (%)")
    fig.suptitle("%s array, part 2: true and recovered Vs, and a 1 km checkerboard (DWS > 0)" % kind.capitalize(),
                 fontsize=9, y=0.97)  # fmt: skip
    fig.savefig(os.path.join(out, "5_inversion.png"), bbox_inches="tight")
    plt.close(fig)


def main():
    kind, c1, c2, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    cfg1, out1, d1 = load(c1)
    _, out2, d2 = load(c2)
    fig_setup(kind, out)
    fig_raw(kind, cfg1, out)
    fig_ccf(out1, out2, out, kind)
    fig_dispersion(d1, d2, c2, out, kind)
    fig_inversion(kind, out2, out)


if __name__ == "__main__":
    main()
