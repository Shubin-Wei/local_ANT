"""Figures comparing lant's results with the true models (README of the synthetic example).

python scripts/compare.py setup OUT.png [START_MODEL_CSV]              station layout, noise sources and true 1-D models
python scripts/compare.py waveforms OUT.png RAW_DIR                     simulated raw records: gap, glitch and 60 s snippet
python scripts/compare.py dispersion OUT.png A_CONFIG [A_CONFIG ...]    part A: measured phase and group velocities
                                                                        of every model against its theory
python scripts/compare.py model OUT B_DIR [z1,z2,..]                    part B: true and recovered Vs perturbation in depth
                                                                        slices (OUT_slices.png) and sections
                                                                        (OUT_sections.png)
python scripts/compare.py pairs OUT.png C_DIR LABEL=OUTPUT [LABEL=OUTPUT ...]
                                                                part C: every accepted phase velocity against the
                                                                true path average of its pair, and which pairs are
                                                                accepted, for up to three lant runs
"""

import os
import sys

import modes as M
import numpy as np

sys.path.insert(0, os.path.join(M.HERE, "..", "..", ".."))


PHASE, GROUP = "#1f4e9c", "#c8102e"  # one colour per quantity in every figure of the example


def _stats(tab, key, freqs, f0, theo):
    """Median, 16 and 84 % of the accepted values at each frequency with at least 10 of them, and the deviation of
    the median from the theory (%) -> 4 arrays over freqs (NaN where fewer)."""
    out = np.full((4, len(freqs)), np.nan)
    for i, f in enumerate(freqs):
        x = tab[key][(tab["frequency_hz"] == f) & np.isfinite(tab[key])]
        if x.size >= 10:
            out[:3, i] = np.median(x), *np.percentile(x, [16, 84])
            out[3, i] = 100 * (out[0, i] / np.interp(f, f0, theo) - 1)
    return out


def dispersion(out, configs):
    """Part A: per model, the theoretical fundamental mode (lines) and the median and 16-84 % range of the accepted
    phase and group velocities (points and bars) above, their deviation from the theory below."""
    from matplotlib.ticker import MultipleLocator

    from lant import config as C
    from lant.inversion.run import read_dispersion
    from lant.plotting import style
    from lant.plotting.style import plt

    style.apply()
    n = len(configs)
    fig, axs = plt.subplots(
        2,
        n,
        figsize=(5.6 * n, 6.6),
        squeeze=False,
        sharex="col",
        gridspec_kw=dict(height_ratios=[2.6, 1], hspace=0.06, wspace=0.18),
    )
    worst = 0.0
    for col, path in enumerate(configs):
        cfg = C.load(path)
        name = open(os.path.join(os.path.dirname(cfg["output_dir"]), "info.txt")).read().split()[1].rstrip(";")
        tab = read_dispersion(os.path.join(cfg["output_dir"], "3_disp", "data", "dispersion.csv"))
        modes = M.read_table(os.path.join(M.HERE, "modes_%s.csv" % name))
        f0, c0, u0, _ = modes[0]
        freqs = np.unique(tab["frequency_hz"])
        ax, bx = axs[:, col]
        top = 0.0
        for key, theo, colour, what in (("c_kms", c0, PHASE, "Phase"), ("u_kms", u0, GROUP, "Group")):
            med, lo, hi, dev = _stats(tab, key, freqs, f0, theo)
            ok = np.isfinite(med)
            ax.plot(f0, theo, "-", color=colour, lw=1.4, label="%s velocity, theory" % what)
            ax.errorbar(
                freqs[ok],
                med[ok],
                yerr=[med[ok] - lo[ok], hi[ok] - med[ok]],
                fmt="o",
                ms=3.6,
                mfc="white",
                mec=colour,
                mew=1.0,
                ecolor=colour,
                elinewidth=0.8,
                capsize=0,
                label="%s velocity, lant" % what,
            )
            bx.plot(freqs[ok], dev[ok], "o-", ms=3.2, lw=1.0, color=colour, mfc="white", mew=1.0)
            worst = max(worst, np.nanmax(np.abs(dev)))
            top = max(top, np.nanmax(hi), np.interp(freqs[0], f0, theo))
        fm, cm = modes[1][:2]  # the first higher mode, for orientation
        ax.plot(fm, cm, "--", color="0.6", lw=1.0)
        ax.set_xlim(freqs[0] / 1.08, freqs[-1] * 1.08)
        ax.set_ylim(0.5, 0.1 * np.ceil(10 * top * 1.12))
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
        ax.yaxis.set_minor_locator(MultipleLocator(0.1))
        x_lab = freqs[-1] / 2.2
        ax.text(x_lab, np.interp(x_lab, fm, cm) - 0.06, "first higher mode", color="0.45", ha="left", va="top", size=12)
        ax.set_title("(%s) model %s" % ("ab"[col], name), loc="left", fontsize=15)
        ax.set_ylabel("Velocity (km/s)" if col == 0 else "")
        bx.axhline(0, color="0.4", lw=0.8)
        bx.set_ylabel("Deviation (%)" if col == 0 else "")
        bx.set_xlabel("Frequency (Hz)")
        style.log_axis(bx.xaxis)
    h, lab = axs[0, 0].get_legend_handles_labels()  # one legend for both models, above them
    fig.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, 0.915), ncol=4, fontsize=12, handlelength=1.6)
    lim = 5 * np.ceil(worst / 5 + 0.05)
    for bx in axs[1]:  # one scale for all models
        bx.set_ylim(-lim, lim)
    style.save(fig, os.path.splitext(out)[0])


def model(out, bdir, depths=(0.06, 0.15, 0.3, 0.4)):
    """Vs perturbation from the median of each depth, of the true model and of lant's model (at the nodes crossed by
    rays, DWS > 0, as lant checker's recovery.csv): the usual way of showing a synthetic recovery test.  The median,
    not the mean: the anomalies cover a minority of the area, so the background is at zero."""
    from lant import config as C
    from lant import geo
    from lant import stations as ST
    from lant.plotting.inv_figures import grid_model

    cfg = C.load(os.path.join(bdir, "config.yaml"))
    sta = ST.read_csv(os.path.join(cfg["output_dir"], "1_clean", "data", "stations_used.csv"))
    r = np.loadtxt(os.path.join(cfg["output_dir"], "4_inv", "data", "vs_model.csv"), delimiter=",", skiprows=1)
    from scipy.interpolate import RegularGridInterpolator

    rays = grid_model(r[:, [0, 1, 2, 5]])[3] > 0  # DWS > 0 [nlon, nlat, nz]
    t = np.loadtxt(os.path.join(bdir, "true_model.csv"), delimiter=",", skiprows=1)
    Tg, Rg = grid_model(t[:, :4]), grid_model(r[:, :4])  # the true model is on a finer grid
    LO, LA = np.meshgrid(Rg[0], Rg[1], indexing="ij")
    ftrue = RegularGridInterpolator(Tg[:3], Tg[3], bounds_error=False)

    def perturbation(g, at_rays):
        """g: (lon, lat, dep, V); at_rays(z) -> its values at depth z at the nodes crossed by rays at lant's depth
        nearest to z; the perturbation from their median at each depth of g."""
        median = np.array([np.nanmedian(at_rays(z)) for z in g[2]])
        return g[0], g[1], g[2], 100 * (g[3] / median[None, None, :] - 1)

    def near(z):
        return rays[:, :, int(np.argmin(np.abs(Rg[2] - z)))]

    R = perturbation(Rg, lambda z: Rg[3][:, :, int(np.argmin(np.abs(Rg[2] - z)))][near(z)])
    T = perturbation(Tg, lambda z: ftrue(np.c_[LO[near(z)], LA[near(z)], np.full(near(z).sum(), z)]))
    zmax = float(R[2][-2])  # the deepest inverted node (the last one is the fixed half-space)
    ft = RegularGridInterpolator(T[:3], T[3], bounds_error=False)
    lon, lat, dep, V = R
    with open(out + "_recovery.csv", "w") as fh:  # per inverted node depth: correlation and slope, lant on true
        fh.write("depth_km,correlation,slope\n")
        for k, z in enumerate(dep[:-1]):
            inside = rays[:, :, k]
            x = ft(np.c_[LO[inside], LA[inside], np.full(inside.sum(), z)])
            y = V[:, :, k][inside]
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() > 10 and np.std(x[ok]) > 0.5:
                fh.write(
                    "%.3f,%.3f,%.3f\n"
                    % (z, np.corrcoef(x[ok], y[ok])[0, 1], np.dot(x[ok], y[ok]) / np.dot(x[ok], x[ok]))
                )
    # colour range: 60 % of the largest true perturbation, down to 1, 2, 3 or 5 x 10^k (strong anomalies saturate,
    # weak ones stay visible)
    top = geo.nice_number(0.6 * np.nanmax(np.abs(T[3])), "down", (1.0, 2.0, 3.0, 5.0))
    frame = _Frame(sta)
    _slices(out + "_slices", frame, T, R, depths, top)
    _sections(out + "_sections", frame, T, R, zmax, top)


class _Frame:
    """Kilometres east and north of the centre of the stations (the coordinates of a synthetic test), the convex
    hull of the stations and the two section lines."""

    def __init__(self, sta):
        from lant import geo
        from lant.plotting import maps

        lon = np.array([s["lon"] for s in sta.values()])
        lat = np.array([s["lat"] for s in sta.values()])
        self.lon0, self.lat0 = float(lon.mean()), float(lat.mean())
        self.kx, self.ky = geo.km_per_degree(self.lat0)
        self.x, self.y = self.km(lon, lat)
        self.hull = maps.hull_ring(self.x, self.y)
        self.lines = [(n, self.km(*a), self.km(*b)) for n, a, b in maps.section_lines(sta)]
        pad = 0.08 * max(np.ptp(self.x), np.ptp(self.y))
        self.region = [self.x.min() - pad, self.x.max() + pad, self.y.min() - pad, self.y.max() + pad]

    def km(self, lon, lat):
        return (np.asarray(lon) - self.lon0) * self.kx, (np.asarray(lat) - self.lat0) * self.ky

    def sampler(self, g):
        """Bilinear interpolation of a model (lon, lat, depth, V) at points (x km, y km, depth)."""
        from scipy.interpolate import RegularGridInterpolator

        x, y = self.km(g[0], self.lat0)[0], self.km(self.lon0, g[1])[1]
        return RegularGridInterpolator((x, y, g[2]), g[3], bounds_error=False)


def _grid(values, x, y):
    import xarray as xr

    return xr.DataArray(values, coords=dict(y=y, x=x), dims=("y", "x"))


def _colorbar(cv, cpt, x, y, length, top):
    from lant import geo

    step = geo.nice_number(top / 2, "down", (1.0, 2.0, 5.0))  # annotations on 1-2-5
    cv.colorbar(
        length,
        11,
        12,
        cmap=cpt,
        position="x%.3fc/%.3fc+w%.2fc/0.3c+h+jTC+e" % (x, y, length),
        frame=["xa%gf%g+l@~D@~Vs (%%)" % (step, step / 2)],
    )


def _slices(out, fr, T, R, depths, top):
    """Depth slices of the true (upper row) and recovered (lower row) perturbation, the outline of the true
    anomalies (+-5 %) on the recovered ones, the stations and, on the first panel, the section lines."""

    from lant.plotting import gmt as G
    from lant.plotting import maps

    W, E, S, N = fr.region
    pw = 4.4
    ph = pw * (N - S) / (E - W)
    gx, gy, x0, y0 = 0.3, 0.75, 1.6, 3.4
    xs, ys = np.linspace(W, E, 300), np.linspace(S, N, int(300 * (N - S) / (E - W)))
    X, Y = np.meshgrid(xs, ys)
    blank = ~maps.inside_polygon(X, Y, fr.hull)
    st = G.nice_step(E - W, 3)
    true_f = fr.sampler(T)

    def make(cv, relief):
        fig = cv.fig
        cpt = cv.cpt("dv", G.CHECK_CPT, -top, top, reverse=True)
        for row, (name, g) in enumerate((("True model", T), ("Recovered by lant", R))):
            f = fr.sampler(g)
            for col, z in enumerate(depths):
                cv.at(x0 + col * (pw + gx), y0 + (1 - row) * (ph + gy))
                Rg, J = [W, E, S, N], "X%gc/%gc" % (pw, ph)
                v = f(np.c_[X.ravel(), Y.ravel(), np.full(X.size, z)]).reshape(X.shape)
                v[blank] = np.nan
                fig.grdimage(_grid(v, xs, ys), cmap=cpt, nan_transparent=True, region=Rg, projection=J)
                if row == 1:
                    t = true_f(np.c_[X.ravel(), Y.ravel(), np.full(X.size, z)]).reshape(X.shape)
                    if np.nanmax(np.abs(t)) > 5:
                        fig.grdcontour(_grid(t, xs, ys), levels="-5,5", pen="0.7p,black,-", region=Rg, projection=J)
                fig.plot(x=fr.x, y=fr.y, style="t0.09c", pen="0.25p,gray45", region=Rg, projection=J)
                if row == 0 and col == 0:
                    for n, a, b in fr.lines:
                        fig.plot(x=[a[0], b[0]], y=[a[1], b[1]], pen="0.8p,black,-")
                        fig.text(
                            x=[a[0], b[0]],
                            y=[a[1], b[1]],
                            text=[n, n + "'"],
                            font="10p,%s,black" % G.BOLD,
                            fill="white@20",
                            clearance="0.04c/0.02c",
                            justify="CM",
                            no_clip=True,
                        )
                frame = [
                    "%s%sne" % ("W" if col == 0 else "w", "S" if row == 1 else "s"),
                    "xa%gf%g%s" % (st, st / 2, "+lEast (km)" if row == 1 else ""),
                    "ya%gf%g%s" % (st, st / 2, "+lNorth (km)" if col == 0 else ""),
                ]
                fig.basemap(region=Rg, projection=J, frame=frame)
                fig.text(
                    position="TL",
                    text="(%s)" % "abcdefgh"[row * len(depths) + col],
                    font="11p,%s" % G.FONT,
                    offset="0.1c/-0.1c",
                    justify="TL",
                    fill="white@20",
                    clearance="0.04c/0.02c",
                )
                if row == 0:
                    fig.text(
                        position="TC",
                        text="%g km" % z,
                        font="12p,%s" % G.FONT,
                        offset="0/0.15c",
                        justify="BC",
                        no_clip=True,
                    )
                if col == 0:
                    fig.text(
                        position="ML",
                        text=name,
                        font="12p,%s" % G.BOLD,
                        angle=90,
                        justify="BC",
                        offset="-1.25c/0",
                        no_clip=True,
                    )
        total = len(depths) * (pw + gx) - gx
        cv.at(x0, y0)
        _colorbar(cv, cpt, total / 2, -1.25, min(9.0, 0.5 * total), top)

    G.draw(dict(plots=dict(relief=None, dpi=300)), make, out)


def _sections(out, fr, T, R, zmax, top):
    """Vertical sections A-A' and B-B' (columns) of the true (upper row) and recovered (lower row) perturbation, the
    outline of the true anomalies (+-5 %) on the recovered ones."""
    from lant import geo
    from lant.plotting import gmt as G

    lens = [float(np.hypot(b[0] - a[0], b[1] - a[1])) for _, a, b in fr.lines]
    cm = 7.6 / max(lens)
    ve = float(np.ceil(0.3 * max(lens) / zmax))  # sections about a third as high as wide
    hgt = zmax * cm * ve
    gx, gy, x0, y0 = 0.9, 0.5, 1.6, 3.4
    zstep = geo.nice_number(zmax / 4, "nearest")
    fs = [fr.sampler(T), fr.sampler(R)]

    def make(cv, relief):
        fig = cv.fig
        cpt = cv.cpt("dv", G.CHECK_CPT, -top, top, reverse=True)
        xpos = 0.0
        for col, ((n, a, b), L) in enumerate(zip(fr.lines, lens)):
            w = L * cm
            s = np.linspace(0, L, 600)
            z = np.linspace(0, zmax, 200)
            S_, Z_ = np.meshgrid(s, z)
            px, py = a[0] + S_ / L * (b[0] - a[0]), a[1] + S_ / L * (b[1] - a[1])
            pts = np.c_[px.ravel(), py.ravel(), Z_.ravel()]
            true = fs[0](pts).reshape(S_.shape)
            for row, name in enumerate(("True model", "Recovered by lant")):
                cv.at(x0 + xpos, y0 + (1 - row) * (hgt + gy))
                Rg, J = [0, L, 0, zmax], "X%.3fc/-%.3fc" % (w, hgt)
                v = true if row == 0 else fs[1](pts).reshape(S_.shape)
                fig.grdimage(_grid(v, s, z), cmap=cpt, region=Rg, projection=J)
                if row == 1:
                    fig.grdcontour(_grid(true, s, z), levels="-5,5", pen="0.7p,black,-", region=Rg, projection=J)
                frame = [
                    "%s%sen" % ("W" if col == 0 else "w", "s" if row == 0 else "S"),
                    "xaf" + ("+lDistance (km)" if row == 1 else ""),
                    "ya%gf%g%s" % (zstep, zstep / 2, "+lDepth (km)" if col == 0 else ""),
                ]
                fig.basemap(region=Rg, projection=J, frame=frame)
                fig.text(
                    position="BL",
                    text="(%s)" % "abcd"[row * 2 + col],
                    font="11p,%s" % G.FONT,
                    offset="0.1c/0.1c",
                    justify="BL",
                    fill="white@20",
                    clearance="0.04c/0.02c",
                )
                if row == 0:
                    for x_, t_, j_ in ((0, n, "BL"), (L, n + "'", "BR")):  # inside the frame's width
                        fig.text(x=x_, y=0, text=t_, font="12p,%s" % G.BOLD, justify=j_, offset="0/0.15c", no_clip=True)
                if col == 0:
                    fig.text(
                        position="ML",
                        text=name,
                        font="12p,%s" % G.BOLD,
                        angle=90,
                        justify="BC",
                        offset="-1.3c/0",
                        no_clip=True,
                    )
            xpos += w + gx
        cv.at(x0, y0)
        _colorbar(cv, cpt, (xpos - gx) / 2, -1.25, min(9.0, 0.5 * (xpos - gx)), top)
        fig.text(
            x=xpos - gx,
            y=0,
            text="V.E. %g:1" % ve,
            font="10p,%s" % G.FONT,
            justify="TR",
            offset="0/-1.25c",
            no_clip=True,
            region=[0, xpos - gx, 0, 1],
            projection="X%gc/1c" % (xpos - gx),
        )

    G.draw(dict(plots=dict(relief=None, dpi=300)), make, out)


def pair_errors(cdir, output):
    """-> freqs, per frequency (n accepted, median, 16 and 84 % of 100 (c / c_true - 1)) and the selection bias
    100 (median c_true of the accepted pairs / median c_true of all pairs at least 2 true wavelengths long - 1)."""
    t = np.genfromtxt(os.path.join(cdir, "pairs_true.csv"), delimiter=",", names=True, dtype=None, encoding="utf-8")
    nf = int(np.sum((t["sta1"] == t["sta1"][0]) & (t["sta2"] == t["sta2"][0])))
    truth = {(t["sta1"][k], t["sta2"][k]): k for k in range(0, len(t), nf)}
    d = np.genfromtxt(
        os.path.join(output, "3_disp", "data", "dispersion.csv"),
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf-8",
    )
    freqs = np.unique(d["frequency_hz"])
    ff = t["frequency_hz"][:nf]
    true_c = {key: np.interp(freqs, ff, t["c_kms"][k : k + nf]) for key, k in truth.items()}
    dist = {key: t["dist_km"][k] for key, k in truth.items()}
    rows = []
    for i, f in enumerate(freqs):
        m = (d["frequency_hz"] == f) & np.isfinite(d["c_kms"])
        keys = list(zip(d["sta1"][m], d["sta2"][m]))
        if len(keys) < 20:
            rows.append((len(keys), np.nan, np.nan, np.nan, np.nan))
            continue
        ct = np.array([true_c[k][i] for k in keys])
        err = 100 * (d["c_kms"][m] / ct - 1)
        pop = [v[i] for k, v in true_c.items() if dist[k] >= 2 * v[i] / f]
        rows.append(
            (len(keys), np.median(err), *np.percentile(err, [16, 84]), 100 * (np.median(ct) / np.median(pop) - 1))
        )
    return freqs, np.array(rows)


def pairs(out, cdir, runs):
    """Part C figure: (a) per-pair error, median (line) and 16-84 % (band), (b) selection bias, against frequency,
    one colour per run."""
    from lant.plotting import style
    from lant.plotting.style import plt

    style.apply()
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.2, 6.4), sharex=True, gridspec_kw=dict(hspace=0.12))
    colours = ["0.2", PHASE, GROUP]
    for n, run in enumerate(runs):
        label, output = run.split("=", 1)
        freqs, r = pair_errors(cdir, output)
        col = colours[n]
        ax.fill_between(freqs, r[:, 2], r[:, 3], color=col, alpha=0.15, lw=0)
        ax.plot(freqs, r[:, 1], "-", lw=1.6, color=col, label=label)
        bx.plot(freqs, r[:, 4], "-", lw=1.6, color=col, label=label)
        print(
            "%s: %d accepted; per-pair error median within %.2f %% (16-84 %%: %.1f to %.1f %%); selection bias %.2f to "
            "%.2f %%"
            % (
                label,
                np.nansum(r[:, 0]),
                np.nanmax(np.abs(r[:, 1])),
                np.nanmin(r[:, 2]),
                np.nanmax(r[:, 3]),
                np.nanmin(r[:, 4]),
                np.nanmax(r[:, 4]),
            )
        )
    for a, title in ((ax, "(a) error of each accepted pair"), (bx, "(b) selection bias")):
        a.axhline(0, color="0.5", lw=0.8)
        a.set_title(title, loc="left", fontsize=14)
    style.log_axis(bx.xaxis)
    ax.set_ylabel(r"$c\,/\,c_\mathrm{true} - 1$ (%)")
    bx.set_ylabel("Accepted / all $-$ 1 (%)")
    bx.set_xlabel("Frequency (Hz)")
    ax.legend(loc="upper left", fontsize=12)
    style.save(fig, os.path.splitext(out)[0])


def setup(out, start_model_csv=None):
    """Array geometry, noise-source disk, and true 1-D Vs models (layered, lvl) with optional lant 1-D inversion."""
    import make_waveforms as MW

    from lant.plotting import style
    from lant.plotting.style import plt

    style.apply()
    xy, names = MW.stations(seed=1)
    r0 = float(np.hypot(*xy.T).max())

    def draw_sources(seed_base, n_win):
        pts = []
        for i in range(n_win):
            rng = np.random.default_rng((seed_base, i + 10))
            src = np.empty((0, 2))
            while len(src) < MW.SOURCES:
                rad = np.sqrt(rng.uniform(0, (3.0 * r0) ** 2, MW.SOURCES))
                az = rng.uniform(0, 2 * np.pi, MW.SOURCES)
                p = np.c_[rad * np.cos(az), rad * np.sin(az)]
                near = np.hypot(p[:, None, 0] - xy[None, :, 0], p[:, None, 1] - xy[None, :, 1]).min(axis=1) < MW.DMIN
                src = np.r_[src, p[~near]]
            pts.append(src[: MW.SOURCES])
        return np.vstack(pts)

    bg_src = draw_sources(7, 5)
    one_src = draw_sources(17, 1)

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.4, 5.0), gridspec_kw=dict(width_ratios=[1.12, 1.0], wspace=0.24))
    th = np.linspace(0, 2 * np.pi, 361)
    ax.plot(3.0 * r0 * np.cos(th), 3.0 * r0 * np.sin(th), "--", color="0.5", lw=1.0, label="Source disk (3R)")
    ax.scatter(bg_src[:, 0], bg_src[:, 1], s=10, color="0.72", lw=0, zorder=1, label="Sources (5 windows)")
    ax.scatter(
        one_src[:, 0], one_src[:, 1], s=18, color="#e67e22", lw=0, zorder=2, label="60 sources (one 100 s window)"
    )

    gapped = {"S008", "S043"}
    dead = {"S091"}
    m_ok = np.array([n not in gapped and n not in dead for n in names])
    m_gap = np.array([n in gapped for n in names])
    m_dead = np.array([n in dead for n in names])
    ax.scatter(
        xy[m_ok, 0], xy[m_ok, 1], marker="^", s=30, fc=PHASE, ec="white", lw=0.4, zorder=4, label="Stations (97)"
    )
    ax.scatter(xy[m_gap, 0], xy[m_gap, 1], marker="^", s=42, fc="white", ec=GROUP, lw=1.2, zorder=5, label="Gapped (2)")
    ax.scatter(xy[m_dead, 0], xy[m_dead, 1], marker="x", s=48, color="k", lw=1.4, zorder=5, label="No data (1)")
    ax.set_aspect("equal")
    lim = 3.25 * r0
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("East (km)")
    ax.set_ylabel("North (km)")
    ax.set_title("(a) Array and noise-source geometry", loc="left", fontsize=14)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        ncol=3,
        fontsize=10.5,
        frameon=False,
        handletextpad=0.4,
        columnspacing=1.0,
    )

    models = M.read_models()

    def step_profile(layers, zmax=1.7):
        zp, vp = [0.0], [layers[0, 2]]
        z = 0.0
        for i in range(len(layers) - 1):
            z += layers[i, 0]
            zp += [z, z]
            vp += [layers[i, 2], layers[i + 1, 2]]
        zp.append(zmax)
        vp.append(layers[-1, 2])
        return np.array(zp), np.array(vp)

    bx.axhspan(0.30, 0.50, color=GROUP, alpha=0.10, zorder=0)
    bx.text(0.88, 0.40, "Low-velocity layer\n(1.70 km/s)", color=GROUP, fontsize=10.5, va="center")
    for name, col, ls in (("layered", PHASE, "-"), ("lvl", GROUP, "--")):
        zp, vp = step_profile(models[name])
        bx.plot(vp, zp, ls, color=col, lw=2.0, label="True: %s" % name)
    if start_model_csv and os.path.exists(start_model_csv):
        sm = np.loadtxt(start_model_csv, delimiter=",", skiprows=1)
        bx.plot(sm[:, 1], sm[:, 0], "k.:", lw=1.4, ms=4.5, label="lant 1-D inversion (layered)")
    bx.set_ylim(1.7, 0.0)
    bx.set_xlim(0.7, 3.6)
    bx.set_xlabel("Vs (km/s)")
    bx.set_ylabel("Depth (km)")
    bx.set_title("(b) True 1-D Vs models", loc="left", fontsize=14)
    bx.legend(loc="lower left", fontsize=11, frameon=True, framealpha=0.88, edgecolor="none")
    fig.subplots_adjust(bottom=0.22, top=0.91)
    style.save(fig, os.path.splitext(out)[0])


def waveforms(out, raw_dir):
    """Simulated raw records: 24 h trace with gap (S008), 50xRMS glitch (S007), and 60 s snippet (S001-S005)."""
    import obspy

    from lant.plotting import style
    from lant.plotting.style import plt

    style.apply()
    fig, (ax, bx, cx) = plt.subplots(3, 1, figsize=(9.2, 8.8), gridspec_kw=dict(hspace=0.60))

    # (a) 24 h record with gap (S008)
    st8 = obspy.read(os.path.join(raw_dir, "S008.mseed"))
    t0 = obspy.UTCDateTime("2024-01-01T00:00:00")
    rms8 = float(np.sqrt(np.mean(np.concatenate([tr.data[::50].astype(float) for tr in st8]) ** 2)))
    for tr in st8:
        step = max(1, int(tr.stats.sampling_rate))  # 1 s stride for crisp 24 h overview
        d = tr.data[::step].astype(float) / rms8
        t_hr = (tr.stats.starttime - t0 + np.arange(d.size) * step / tr.stats.sampling_rate) / 3600.0
        ax.plot(t_hr, d, color="0.25", lw=0.45)
    ax.axvspan(3.0, 5.5, color=GROUP, alpha=0.14)
    ax.text(4.25, 4.9, "2.5 h gap\n(NaN)", color=GROUP, fontsize=10, ha="center", va="top")
    ax.set_xlim(0, 24)
    ax.set_xticks(range(0, 25, 3))
    ax.set_ylim(-5.5, 5.8)
    ax.set_xlabel("Time (UTC hour)")
    ax.set_ylabel("Amp. / RMS")
    ax.set_title("(a) 24-hour raw record with a data gap (S008)", loc="left", fontsize=13.5)

    # (b) 10-min window around a 50xRMS glitch (S007)
    tr7 = obspy.read(os.path.join(raw_dir, "S007.mseed"))[0]
    d7 = tr7.data.astype(float)
    rms7 = float(np.sqrt(np.mean(d7[::50] ** 2)))
    peak_i = int(np.argmax(np.abs(d7)))
    fs7 = float(tr7.stats.sampling_rate)
    hw = int(300 * fs7)
    i0, i1 = max(0, peak_i - hw), min(d7.size, peak_i + hw)
    t_rel = (np.arange(i0, i1) - peak_i) / fs7
    bx.plot(t_rel, d7[i0:i1] / rms7, color="0.2", lw=0.55)
    bx.axhline(10, color=GROUP, ls="--", lw=1.1, label="lant cc threshold (±10×RMS)")
    bx.axhline(-10, color=GROUP, ls="--", lw=1.1)
    bx.text(14, 0.72 * np.max(np.abs(d7[i0:i1]) / rms7), "2 s glitch (> 50×RMS)", color=GROUP, fontsize=10.5)
    bx.set_xlim(-300, 300)
    bx.set_xlabel("Time relative to glitch (s)")
    bx.set_ylabel("Amp. / RMS")
    bx.set_title("(b) Amplitude glitch rejected by lant cc (S007, 10-minute window)", loc="left", fontsize=13.5)
    bx.legend(loc="upper left", fontsize=10.5, frameon=True, framealpha=0.88, edgecolor="none")

    # (c) 15-second raw waveform snippet across 5 stations
    for idx, sta in enumerate(("S001", "S002", "S003", "S004", "S005")):
        tr = obspy.read(os.path.join(raw_dir, "%s.mseed" % sta))[0]
        fs = float(tr.stats.sampling_rate)
        j0, j1 = int(1000 * fs), int(1015 * fs)
        seg = tr.data[j0:j1].astype(float)
        seg = seg / (3.4 * float(np.sqrt(np.mean(seg**2))))
        t_s = np.arange(seg.size) / fs
        cx.plot(t_s, seg + idx, color=PHASE, lw=0.75)
    cx.set_xlim(0, 15)
    cx.set_ylim(-0.8, 4.8)
    cx.set_yticks(range(5))
    cx.set_yticklabels(["S001", "S002", "S003", "S004", "S005"])
    cx.set_xlabel("Time (s)")
    cx.set_ylabel("Station")
    cx.set_title("(c) 15-second continuous noise waveforms (S001–S005)", loc="left", fontsize=13.5)

    fig.subplots_adjust(top=0.94, bottom=0.07)
    style.save(fig, os.path.splitext(out)[0])


if __name__ == "__main__":
    if sys.argv[1] == "setup":
        setup(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
    elif sys.argv[1] == "waveforms":
        waveforms(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "dispersion":
        dispersion(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == "pairs":
        pairs(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        model(
            sys.argv[2], sys.argv[3], *([tuple(float(v) for v in sys.argv[4].split(","))] if len(sys.argv) > 4 else [])
        )
