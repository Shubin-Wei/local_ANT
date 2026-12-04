"""Figures comparing lant's results with the true models (README of the synthetic example).

python compare.py dispersion OUT.png A_CONFIG [A_CONFIG ...]   part A: measured phase and group velocities
                                                                of every model against its theory
python compare.py model OUT B_DIR [z1,z2,..]                    part B: true and recovered Vs perturbation in depth
                                                                slices (OUT_slices.png) and sections
                                                                (OUT_sections_true.png, OUT_sections_lant.png)
python compare.py pairs OUT.png C_DIR LABEL=OUTPUT [LABEL=OUTPUT ...]
                                                                part C: every accepted phase velocity against the
                                                                true path average of its pair, and which pairs are
                                                                accepted, for lant runs with different references
"""

import os
import sys

import modes as M
import numpy as np

sys.path.insert(0, os.path.join(M.HERE, "..", ".."))


def dispersion(out, configs):
    from lant import config as C
    from lant.inversion.run import read_dispersion
    from lant.plotting import style
    from lant.plotting.style import plt

    style.apply()
    fig, axs = plt.subplots(
        2,
        len(configs),
        figsize=(6.2 * len(configs), 8.6),
        squeeze=False,
        gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08, wspace=0.22),
    )
    worst = 0.0
    for col, path in enumerate(configs):
        cfg = C.load(path)
        name = open(os.path.join(os.path.dirname(cfg["output_dir"]), "info.txt")).read().split()[1].rstrip(";")
        tab = read_dispersion(os.path.join(cfg["output_dir"], "3_disp", "dispersion.csv"))
        modes = M.read_table(os.path.join(M.HERE, "modes_%s.csv" % name))
        f0, c0, u0, _ = modes[0]
        ax, bx = axs[0, col], axs[1, col]
        freqs = np.unique(tab["frequency_hz"])
        for key, theo, colour, lab in (("c_kms", c0, "k", "phase"), ("u_kms", u0, style.BLUE, "group")):
            v = tab[key]
            med, lo, hi, dev, sd = [], [], [], [], []
            for f in freqs:
                x = v[(tab["frequency_hz"] == f) & np.isfinite(v)]
                t = np.interp(f, f0, theo)
                if x.size >= 10:
                    med.append(np.median(x))
                    lo.append(np.percentile(x, 16))
                    hi.append(np.percentile(x, 84))
                    dev.append(100 * (np.median(x) / t - 1))
                    sd.append(100 * 0.5 * (np.percentile(x, 84) - np.percentile(x, 16)) / t)
                else:
                    med.append(np.nan), lo.append(np.nan), hi.append(np.nan), dev.append(np.nan), sd.append(np.nan)
            ax.fill_between(freqs, lo, hi, color=colour, alpha=0.18, lw=0)
            ax.plot(freqs, med, "o", ms=3.5, color=colour, label="lant, %s (median, 16-84 %%)" % lab)
            m = (f0 >= freqs[0] / 1.2) & (f0 <= freqs[-1] * 1.2)
            ax.plot(
                f0[m], theo[m], "-", color=style.RED if lab == "phase" else "#ff7f0e", lw=1.6, label="theory, %s" % lab
            )
            bx.fill_between(
                freqs, np.array(dev) - np.array(sd), np.array(dev) + np.array(sd), color=colour, alpha=0.18, lw=0
            )
            bx.plot(freqs, dev, "o-", ms=3, lw=1, color=colour)
            worst = max(worst, np.nanmax(np.abs(dev)))
        for m_, (fm, cm, um, _) in modes.items():  # the first higher mode, for orientation
            if m_ == 1:
                ax.plot(fm, cm, ":", color="0.5", lw=1.2, label="theory, first higher mode (phase)")
        style.log_axis(ax.xaxis)
        style.log_axis(bx.xaxis)
        ax.set_xlim(freqs[0] / 1.05, freqs[-1] * 1.05)
        bx.set_xlim(ax.get_xlim())
        ax.tick_params(labelbottom=False)
        ax.set_ylabel("Velocity (km/s)")
        ax.text(0.03, 0.04, "model: %s" % name, transform=ax.transAxes, fontsize=14)
        ax.legend(loc="upper right", fontsize=10)
        bx.axhline(0, color="0.3", lw=0.8)
        bx.set_ylabel("lant / theory - 1 (%)")
        bx.set_xlabel("Frequency (Hz)")
    for bx in axs[1]:  # one scale for all models, wide enough for every median
        bx.set_ylim(-2.5 * np.ceil(worst / 2.5 + 0.2), 2.5 * np.ceil(worst / 2.5 + 0.2))
    style.save(fig, os.path.splitext(out)[0])


def model(out, bdir, depths=(0.06, 0.15, 0.3, 0.4)):
    """Vs perturbation from the mean of each depth, of the true model and of lant's model (at the nodes crossed by
    rays, DWS > 0, as lant checker's recovery.csv): the usual way of showing a synthetic recovery test."""
    from lant import config as C
    from lant import stations as ST
    from lant.plotting import maps
    from lant.plotting.inv_figures import grid_model

    cfg = C.load(os.path.join(bdir, "config.yaml"))
    sta = ST.read_csv(os.path.join(cfg["output_dir"], "1_clean", "stations_used.csv"))
    r = np.loadtxt(os.path.join(cfg["output_dir"], "4_inv", "vs_model.csv"), delimiter=",", skiprows=1)
    from scipy.interpolate import RegularGridInterpolator

    rays = grid_model(r[:, [0, 1, 2, 5]])[3] > 0  # DWS > 0 [nlon, nlat, nz]
    t = np.loadtxt(os.path.join(bdir, "true_model.csv"), delimiter=",", skiprows=1)
    Tg, Rg = grid_model(t[:, :4]), grid_model(r[:, :4])  # the true model is on a finer grid
    LO, LA = np.meshgrid(Rg[0], Rg[1], indexing="ij")
    ftrue = RegularGridInterpolator(Tg[:3], Tg[3], bounds_error=False)

    def perturbation(g, at_rays):
        """g: (lon, lat, dep, V); at_rays(z) -> its values at depth z at the nodes crossed by rays at lant's depth
        nearest to z; the perturbation from their mean at each depth of g."""
        mean = np.array([np.nanmean(at_rays(z)) for z in g[2]])
        return g[0], g[1], g[2], 100 * (g[3] / mean[None, None, :] - 1)

    def near(z):
        return rays[:, :, int(np.argmin(np.abs(Rg[2] - z)))]

    R = perturbation(Rg, lambda z: Rg[3][:, :, int(np.argmin(np.abs(Rg[2] - z)))][near(z)])
    T = perturbation(Tg, lambda z: ftrue(np.c_[LO[near(z)], LA[near(z)], np.full(near(z).sum(), z)]))
    zmax = float(R[2][-2])  # the deepest inverted node (the last one is the fixed half-space)
    layers, labels = [], []
    for name, (lon, lat, dep, V) in (("True", T), ("lant", R)):
        LO, LA = np.meshgrid(lon, lat, indexing="ij")
        for z in depths:
            kk = int(np.clip(np.searchsorted(dep, z), 1, len(dep) - 1))  # linear in depth between the nodes
            w = (z - dep[kk - 1]) / (dep[kk] - dep[kk - 1])
            layers.append((LO.ravel(), LA.ravel(), ((1 - w) * V[:, :, kk - 1] + w * V[:, :, kk]).ravel()))
            labels.append("%s, %g km" % (name, z))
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
    lines = maps.section_lines(sta)
    top = 5 * np.ceil(0.7 * np.nanmax(np.abs(T[3])) / 5)  # colour range: 70 % of the largest true perturbation
    maps.panels(
        cfg,
        layers,
        labels,
        sta,
        out + "_slices",
        "polar",
        (-top, top),
        "a%gf%g" % (top / 2, top / 10),
        "@~D@~Vs (%)",
        overlay=maps.line_overlay(lines),
        reverse=True,
    )
    for name, (lon, lat, dep, V) in (("true", T), ("lant", R)):
        maps.sections(
            cfg,
            (lon, lat, dep, V),
            sta,
            lines,
            (-top, top),
            out + "_sections_" + name,
            zmax=zmax,
            cpt="polar",
            reverse=True,
            label="@~D@~Vs (%)",
            contours=False,
        )


def pair_errors(cdir, output):
    """-> freqs, per frequency (n accepted, median, 16 and 84 % of 100 (c / c_true - 1)) and the selection bias
    100 (median c_true of the accepted pairs / median c_true of all pairs at least 2 true wavelengths long - 1)."""
    t = np.genfromtxt(os.path.join(cdir, "pairs_true.csv"), delimiter=",", names=True, dtype=None, encoding="utf-8")
    nf = int(np.sum((t["sta1"] == t["sta1"][0]) & (t["sta2"] == t["sta2"][0])))
    truth = {(t["sta1"][k], t["sta2"][k]): k for k in range(0, len(t), nf)}
    d = np.genfromtxt(
        os.path.join(output, "3_disp", "dispersion.csv"), delimiter=",", names=True, dtype=None, encoding="utf-8"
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
    """Part C figure: per-pair error (median: line; 16 and 84 %: dashed) and selection bias against frequency, one
    colour per run."""
    from lant.plotting import style
    from lant.plotting.style import plt

    style.apply()
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.5, 7.0), sharex=True, gridspec_kw=dict(hspace=0.08))
    colours = ["k", style.BLUE, style.RED, "#ff7f0e"]
    for n, run in enumerate(runs):
        label, output = run.split("=", 1)
        freqs, r = pair_errors(cdir, output)
        col = colours[n % len(colours)]
        for j in (2, 3):  # 16 and 84 %
            ax.plot(freqs, r[:, j], "--", lw=0.9, color=col)
        ax.plot(freqs, r[:, 1], "o-", ms=3, lw=1.2, color=col, label=label)
        bx.plot(freqs, r[:, 4], "o-", ms=3, lw=1.2, color=col, label=label)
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
    for a in (ax, bx):
        a.axhline(0, color="0.3", lw=0.8)
        style.log_axis(a.xaxis)
    ax.set_ylabel("c / c_true - 1, each pair (%)")
    bx.set_ylabel("Selection bias (%)")
    bx.set_xlabel("Frequency (Hz)")
    ax.legend(loc="upper left", fontsize=10)
    style.save(fig, os.path.splitext(out)[0])


if __name__ == "__main__":
    if sys.argv[1] == "dispersion":
        dispersion(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == "pairs":
        pairs(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        model(
            sys.argv[2], sys.argv[3], *([tuple(float(v) for v in sys.argv[4].split(","))] if len(sys.argv) > 4 else [])
        )
