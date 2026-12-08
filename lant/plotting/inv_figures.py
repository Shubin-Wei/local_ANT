"""Figures of step 4 (4_inv/figures) and of the resolution test (5_checker_*/figures):

start_model.png  the average curve with the fit of the starting model, and the starting model
residuals.png    travel-time residuals of the starting and the final model (kept travel times)
paths.png        the paths of the shortest, a middle and the longest period (GMT)
slices.png       Vs at the slice depths (plots.slice_depths_km), each with its own colour range, with the two
                 section lines (GMT); not for a line array
sections.png     Vs along the two principal directions of the station distribution through its centre (a line
                 array: along the line), with contours, the relief along the line and the stations near it (GMT)
checker.png      the input checkerboard and the recovered one at the slice depths; a line array: along the line
                 (GMT)
"""

import os

import numpy as np

from .. import geo
from .. import stations as ST
from . import maps, style
from .style import plt


def grid_model(rows):
    """rows lon lat depth value -> (lon, lat, depth, V [nlon, nlat, nz])."""
    lon, lat, dep = (np.unique(np.round(rows[:, k], 6)) for k in range(3))
    V = np.full((len(lon), len(lat), len(dep)), np.nan)
    i = np.searchsorted(lon, np.round(rows[:, 0], 6))
    j = np.searchsorted(lat, np.round(rows[:, 1], 6))
    k = np.searchsorted(dep, np.round(rows[:, 2], 6))
    V[i, j, k] = rows[:, 3]
    return lon, lat, dep, V


MAX_SLICES = 12  # depth slices drawn at most (three rows of four): every inverted node up to that


def slice_depths(cfg, dep):
    want = cfg["plots"]["slice_depths_km"]
    if want:
        return [float(dep[np.argmin(np.abs(dep - z))]) for z in want]
    free = dep[:-1] if len(dep) > 1 else dep  # the last node is the fixed half-space, not inverted
    idx = np.unique(np.round(np.linspace(0, len(free) - 1, min(MAX_SLICES, len(free)))).astype(int))
    return [float(free[i]) for i in idx]


def make(cfg, step, pdir):
    style.apply()
    dpi = int(cfg["plots"]["dpi"])
    start_model(step, dpi)
    residuals(pdir, step.fig("residuals"), dpi)
    try:
        paths(cfg, pdir, ST.used(cfg), step.fig("paths"), step.say)
    except Exception as exc:
        step.say("  paths not drawn: %s" % exc)
    a = np.loadtxt(step.path("vs_model.csv"), delimiter=",", skiprows=1)
    sta = ST.used(cfg)
    lon, lat, dep, V = grid_model(a[:, :4])
    is_line = cfg["data"]["array"] == "line"
    draw_sections = is_line or cfg["plots"]["sections"]
    lines = maps.section_lines(sta, line=is_line) if draw_sections else None
    inside = _inside(sta, lon, lat, len(dep), is_line) & np.isfinite(V)
    vr = cfg["plots"]["vs_range_kms"] or list(_nice_range(*(float(np.nanpercentile(V[inside], q)) for q in (2, 98))))
    if is_line:
        step.say("  line array (data.array = line): the section along the line, no depth slices")
    else:
        try:
            slices(cfg, step, lon, lat, dep, V, inside[:, :, 0], sta, lines)
        except Exception as exc:
            step.say("  slices not drawn: %s" % exc)
    if not draw_sections:
        sec_png = step.fig("sections") + ".png"
        if os.path.exists(sec_png):
            os.remove(sec_png)
        step.say("  sections skipped (plots.sections = false)")
        return
    try:
        maps.sections(
            cfg,
            (lon, lat, dep, V),
            sta,
            lines,
            vr,
            step.fig("sections"),
            zmax=dep[-2] if len(dep) > 2 else dep[-1],
            log=step.say,
        )
    except Exception as exc:
        step.say("  sections not drawn: %s" % exc)


def _nice_range(lo, hi):
    if hi <= lo:
        return float(lo), float(hi)
    s = geo.nice_number((hi - lo) / 10, "nearest", (1.0, 2.0, 5.0))
    return float("%.6g" % (s * np.floor(lo / s + 1e-9))), float("%.6g" % (s * np.ceil(hi / s - 1e-9)))


def slices(cfg, step, lon, lat, dep, V, inside, sta, lines):
    """Vs at the slice depths, each with its own colour range (2-98 % of the nodes under the stations), as depth
    slices are usually drawn when Vs changes much more with depth than laterally (e.g. Fang et al. 2015)."""
    LO, LA = np.meshgrid(lon, lat, indexing="ij")
    layers, ranges, annots = [], [], []
    for z in slice_depths(cfg, dep):
        vz = V[:, :, int(np.argmin(np.abs(dep - z)))]
        lo, hi = _nice_range(*(float(np.nanpercentile(vz[inside], q)) for q in (2, 98)))
        hi = max(hi, lo * 1.001 + 1e-3)
        layers.append((LO.ravel(), LA.ravel(), vz.ravel()))
        ranges.append((lo, hi))
        annots.append(maps.colorbar_ticks(lo, hi))
    labels = ["%g km" % z for z in slice_depths(cfg, dep)]
    maps.panels(
        cfg,
        layers,
        labels,
        sta,
        step.fig("slices"),
        "seis",
        ranges,
        annots,
        "Vs (km/s)",
        overlay=maps.line_overlay(lines) if lines else None,
        log=step.say,
    )


def _inside(sta, lon, lat, nz, line):
    """Nodes inside the convex hull of the stations [nlon, nlat, nz] (for the colour range); for a line array, or
    a spread too narrow to hold a node, the nodes within one node spacing of a station."""
    slon = np.array([s["lon"] for s in sta.values()])
    slat = np.array([s["lat"] for s in sta.values()])
    LO, LA = np.meshgrid(lon, lat, indexing="ij")
    m = np.zeros(LO.shape, bool) if line else maps.inside_polygon(LO, LA, maps.hull_ring(slon, slat))
    if not m.any():
        kx, ky = geo.km_per_degree(float(np.mean(slat)))
        d = np.hypot((LO[..., None] - slon) * kx, (LA[..., None] - slat) * ky).min(axis=-1)
        m = d <= min(np.min(np.diff(lon)) * kx, np.min(np.diff(lat)) * ky)  # one node spacing
    return np.repeat(m[:, :, None], nz, axis=2)


def start_model(step, dpi):
    z, vs = np.loadtxt(step.path("start_model.csv"), delimiter=",", skiprows=1, unpack=True)
    fit = step.path("start_fit.csv")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.0, 4.2))
    if os.path.exists(fit):
        a = np.genfromtxt(fit, delimiter=",", names=True, dtype=None, encoding="utf-8")
        for kind, mk in (("phase", "o"), ("group", "s")):
            m = a["velocity"] == kind
            if m.any():
                ax.plot(
                    a["period_s"][m],
                    a["v_average_kms"][m],
                    "k" + mk,
                    ms=4,
                    mfc="none" if kind == "group" else "k",
                    label="Median of the pairs, %s" % kind,
                )
                pred = a["v_start_model_kms"][m]
                fin = np.isfinite(pred)
                if fin.any():
                    ax.plot(
                        a["period_s"][m][fin],
                        pred[fin],
                        color=style.RED,
                        lw=1.5,
                        ls="-" if kind == "phase" else "--",
                        label="Starting model, %s" % kind,
                    )
        ax.legend()
    style.log_axis(ax.xaxis)
    ax.set_xlabel("Period (s)")
    ax.set_ylabel("Velocity (km/s)")
    bx.plot(vs, z, "k.-")
    bx.invert_yaxis()
    bx.set_xlabel("Vs (km/s)")
    bx.set_ylabel("Depth (km)")
    bx.plot(vs[-1:], z[-1:], "s", color=style.RED, ms=6, label="Fixed half-space")
    bx.legend(loc="lower left")
    style.save(fig, step.fig("start_model"), dpi)


def residuals(pdir, out, dpi):
    first = np.loadtxt(os.path.join(pdir, "residualFirst.dat"), ndmin=2)
    last = np.loadtxt(os.path.join(pdir, "residualLast.dat"), ndmin=2)
    r0 = 1e3 * (first[:, 2] - first[:, 1])[first[:, 5] > 0]
    r1 = 1e3 * (last[:, 2] - last[:, 1])[last[:, 5] > 0]
    lim = np.percentile(np.abs(np.r_[r0, r1]), 99.5) if r0.size else 1.0
    bins = np.linspace(-lim, lim, 61)
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    rms0 = float(np.sqrt(np.mean(r0**2))) if r0.size else 0.0
    rms1 = float(np.sqrt(np.mean(r1**2))) if r1.size else 0.0
    vr = 100.0 * (1.0 - (rms1 / rms0) ** 2) if rms0 > 0 else 0.0
    ax.hist(r0, bins, color="0.75", label="starting model, rms %.1f ms" % rms0)
    ax.hist(
        r1, bins, histtype="step", color="k", lw=1.5, label="final model, rms %.1f ms (var. red. %.0f%%)" % (rms1, vr)
    )
    ax.set_xlabel("Travel-time residual, observed - predicted (ms)")
    ax.set_ylabel("Travel times")
    ax.set_ylim(0, 1.3 * ax.get_ylim()[1])  # room for the legend above the histograms
    ax.legend(loc="upper left")
    style.save(fig, out, dpi)


def _clean_period(t, steps):
    return abs(t / geo.nice_number(t, "nearest", steps) - 1) < 1e-3


def _pick_periods(ks, periods):
    """Prefer clean round periods (1, 2, 5 x 10^k; then 1, 1.5, 2, 2.5, 4, 5, 7.5 x 10^k) over 0.333 s etc."""
    for steps in ((1.0, 2.0, 5.0), (1.0, 1.5, 2.0, 2.5, 4.0, 5.0, 7.5)):
        pool = [k for k in ks if _clean_period(periods[k - 1], steps)]
        if len(pool) >= min(3, len(ks)):
            break
    else:
        pool = list(ks)
    return sorted({int(pool[int(round(q * (len(pool) - 1)))]) for q in (0.0, 0.5, 1.0)})


def paths(cfg, pdir, sta, out, log=print):
    """The paths of the shortest, a middle and the longest period (GMT)."""
    from ..inversion import dsurf_input

    c = dsurf_input.read_control(os.path.join(pdir, "DSurfTomo.in"))
    nrc = len(c.periods_rc)
    rows, per = [], None
    with open(os.path.join(pdir, "surfdata.dat")) as fh:
        for ln in fh:
            f = ln.split()
            if ln.startswith("#"):  # period block knum: phase blocks first, then group blocks
                src, per = (float(f[1]), float(f[2])), int(f[3]) + (nrc if int(f[5]) == 1 else 0)
            elif f:
                rows.append((per, src[1], src[0], float(f[1]), float(f[0])))
    a = np.array(rows)
    ks = np.unique(a[:, 0]).astype(int)
    periods = c.periods_all
    pick = _pick_periods(ks, periods)
    labels = [
        "%g s %s, %d paths" % (float("%.4g" % periods[k - 1]), "phase" if k <= nrc else "group", (a[:, 0] == k).sum())
        for k in pick
    ]

    def overlay(i, cv, R, J):
        m = a[a[:, 0] == pick[i]]
        path = os.path.join(cv.tmp, "paths%d.txt" % i)
        with open(path, "w") as fh:  # one segment per path
            for r in m:
                fh.write(">\n%.6f %.6f\n%.6f %.6f\n" % tuple(r[1:]))
        pen, tr = (0.3, 50) if len(m) < 1000 else (0.15, 85)
        cv.fig.plot(data=path, pen="%gp,black" % pen, transparency=tr, region=R, projection=J)

    maps.panels(cfg, [None] * len(pick), labels, sta, out, ncol=3, show_stations=True, overlay=overlay, log=log)


def checker(cfg, step, pdir, z, vs1d):
    true = np.loadtxt(os.path.join(pdir, "Vs_model.real"), ndmin=2)
    syn = np.loadtxt(os.path.join(pdir, "DSurfTomo.inSyn.dat"), ndmin=2)
    dep = np.unique(np.round(syn[:, 2], 4))
    zs = slice_depths(cfg, dep)[: MAX_SLICES - 1]
    layers, labels = [], []

    def lay(a, zk):
        m = np.abs(a[:, 2] - zk) < 1e-4
        b = np.interp(zk, z, vs1d)
        return a[m, 0], a[m, 1], 100 * (a[m, 3] / b - 1)

    inputs, seen = [], []
    for zk in zs:  # one input panel per distinct pattern (two when the sign is reversed below a depth)
        v = lay(true, zk)[2]
        if not any(np.corrcoef(v, s0)[0, 1] > 0.9 for s0 in seen):
            seen.append(v)
            inputs.append(zk)
    zs = zs[: 4 * int(np.ceil((len(zs) + len(inputs)) / 4)) - len(inputs)] if len(zs) + len(inputs) > 4 else zs
    for i, zk in enumerate(inputs):
        layers.append(lay(true, zk))
        labels.append("Input" if len(inputs) == 1 else "Input, %g km" % zk)
    for zk in zs:
        layers.append(lay(syn, zk))
        labels.append("%g km" % zk)
    amp = 100 * float(cfg["checker"]["amplitude"])
    r = 5 * np.ceil(amp / 5)
    sta = ST.used(cfg)
    is_line = cfg["data"]["array"] == "line"
    lines = maps.section_lines(sta, line=is_line)
    if is_line:  # a line array: the input and the recovered checkerboard along the line

        def pct(a):
            return grid_model(np.c_[a[:, :3], 100 * (a[:, 3] / np.interp(a[:, 2], z, vs1d) - 1)])

        try:
            maps.sections(
                cfg,
                [pct(true), pct(syn)],
                sta,
                lines * 2,
                (-r, r),
                step.fig("checker"),
                zmax=dep[-2] if len(dep) > 2 else dep[-1],
                cpt=maps.G.CHECK_CPT,
                reverse=True,
                label="@~D@~Vs (%)",
                contours=False,
                titles=["Input", "Recovered"],
                log=step.say,
            )
        except Exception as exc:
            step.say("  checkerboard sections not drawn: %s" % exc)
        return
    try:
        maps.panels(
            cfg,
            layers,
            labels,
            sta,
            step.fig("checker"),
            maps.G.CHECK_CPT,
            (-r, r),
            "a%gf%g" % (r / 2, r / 10),
            "@~D@~Vs (%)",
            ncol=4,
            show_stations=True,
            reverse=True,
            log=step.say,
        )
    except Exception as exc:
        step.say("  checkerboard maps not drawn: %s" % exc)
