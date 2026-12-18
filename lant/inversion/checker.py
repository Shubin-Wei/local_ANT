"""Resolution test (lant checker): the checkerboard test (Leveque et al. 1993) on the paths and periods of the
inversion.

The true model is the starting model of lant inv times 1 + a sin(pi x / s) sin(pi y / s) (a = checker.amplitude,
s = the cell size given with --size, at least twice the grid spacing; a line array: 1 + a sin(pi u / s), u along
the line) at the nodes the inversion updates (the outer boundary and the half-space stay); with --flip-depth the
sign of the pattern changes below that depth, to see how anomalies of different depths are separated.  Travel times of the true model are computed for every pair and
period of the inversion (DSurfTomo's synthetic mode), Gaussian noise is added, and the data are inverted with the
same settings as the real data.  Noise: checker.noise auto takes, per period, the robust standard deviation
(1.4826 MAD) of the residuals the 3-D model leaves (so the synthetic data are about as noisy as the real data,
Rawlinson & Spakman 2016); a number is used as the standard deviation in seconds for every period.

Results in OUTPUT/5_checker_<size>km[_flip<depth>km]/data (the figures in its figures/):
  model.csv      lon, lat, depth, true and recovered dVs (% of the starting model), DWS (0: no data), at the nodes
                 of the inversion
  recovery.csv   per depth: nodes with data (DWS > 0), correlation and regression slope of recovered on true
                 perturbation; the slope is the fraction of the anomaly the inversion recovers at that size
"""

import os
import shutil

import numpy as np

from .. import resources
from ..step import Step, data_dir, need
from . import dsurf_input
from . import project as P
from .run import DIR as INV_DIR
from .run import PROJECT, residual_table


def folder(size, flip):
    return "5_checker_%gkm%s" % (size, "" if flip is None else "_flip%gkm" % flip)


def noise_file(cfg, src, dst):
    """noise_seconds.txt: period, kind (0 phase, 1 group) and standard deviation (s) of the noise added to the
    travel times of each period block."""
    rows, _, _ = residual_table(src)
    v = cfg["checker"]["noise"]
    sd = rows[:, 8] if v == "auto" else np.full(len(rows), float(v))
    np.savetxt(
        os.path.join(dst, "noise_seconds.txt"),
        np.c_[rows[:, 0], rows[:, 1], np.nan_to_num(sd)],
        fmt="%.6f %d %.6g",
        header="period_s kind noise_sd_s",
    )
    return sd


def run(cfg, size, flip=None):
    from .. import config as C

    C.check_checker(cfg, size, flip)
    src = data_dir(cfg, INV_DIR, PROJECT)
    need(cfg, INV_DIR, PROJECT, "DSurfTomo.inMeasure.dat")
    # before the step, which would remove the figures of its last run
    check_size(size, dsurf_input.read_control(os.path.join(src, "DSurfTomo.in")).dvxd)
    with Step(cfg, folder(size, flip), ["data", "inv", "checker", "cores"]) as step:
        n_cores, how = resources.cores(cfg["cores"])
        step.say("cores: %d (%s)" % (n_cores, how))
        pdir = step.path(PROJECT)
        if os.path.isdir(pdir):
            shutil.rmtree(pdir)
        os.makedirs(pdir)
        for f in ("surfdata.dat", "MOD"):
            shutil.copy(os.path.join(src, f), pdir)
        pr = dsurf_input.read_project(src)
        c = pr.control
        g = dict(nx=c.nx, ny=c.ny, goxd=float(c.goxd), gozd=float(c.gozd), dvxd=float(c.dvxd), dvzd=float(c.dvzd))
        z = np.asarray(pr.depths, float)
        vs1d = np.asarray(pr.vs[:, 0, 0], float)
        amp = float(cfg["checker"]["amplitude"])
        from ..plotting.maps import section_lines
        from ..stations import used

        is_line = cfg["data"]["array"] == "line"
        lines = section_lines(used(cfg), line=is_line)
        pattern, sign = true_pattern(g, z, float(size), amp, lines[0] if is_line else None, flip)
        P.write_model(os.path.join(pdir, "MOD.true"), z, vs1d, g, header=False, pattern=pattern, depth_sign=sign)
        inv = dict(
            cfg["inv"],
            vs_min=float(c.minvel),
            vs_max=float(c.maxvel),
            weight=float(c.weight),
            damping=float(c.damp),
            iterations=c.maxiter,
            outlier_mad=float(c.threshold),
        )
        P.write_control(
            os.path.join(pdir, "DSurfTomo.in"),
            g,
            c.nz,
            c.nsrc,
            inv,
            dict(phase=list(c.periods_rc), group=list(c.periods_rg)),
            synthetic=1,
        )
        sd = noise_file(cfg, src, pdir)
        step.say(
            "checkerboard: cells %g km, +-%g %%%s; noise per period %.3g-%.3g ms (checker.noise = %s)"
            % (
                size,
                100 * amp,
                "" if flip is None else ", sign reversed below %g km" % flip,
                1e3 * np.nanmin(sd),
                1e3 * np.nanmax(sd),
                cfg["checker"]["noise"],
            )
        )
        from . import dsurf_main
        from .run import Progress

        dsurf_main.run(
            pdir,
            "DSurfTomo.in",
            n_cores,
            dws_file="dws.txt",
            screen=Progress(step.say),
            write_iterations=False,
            vp_vs=P.vp_vs(cfg),
        )
        m = model_rows(pdir, z, vs1d)
        np.savetxt(
            step.path("model.csv"),
            m,
            fmt=("%.6f", "%.6f", "%.4f", "%.3f", "%.3f", "%.6g"),
            delimiter=",",
            header="lon,lat,depth_km,true_dvs_percent,dvs_percent,dws",
            comments="",
        )
        rec = recovery(m)
        np.savetxt(
            step.path("recovery.csv"),
            rec,
            fmt=("%.4f", "%d", "%.3f", "%.3f"),
            delimiter=",",
            header="depth_km,nodes_with_data,correlation,slope",
            comments="",
        )
        for row in rec:
            step.say("  depth %.3f km: %d nodes with data, correlation %.2f, slope %.2f" % tuple(row))
        step.number("median slope over the depths", round(float(np.nanmedian(rec[:, 3])), 3))
        step.say(
            "NOTE: the checkerboard shows how the paths and the regularization resolve a pattern of this size; it is "
            "computed with the inversion's own forward calculation, so wrong cycle counts, higher modes and the ray "
            "approximation do not show in it (methods, section 7)"
        )
        from ..plotting import inv_figures

        inv_figures.checker(cfg, step, pdir, z, vs1d)
        shutil.rmtree(pdir)


def check_size(size, dvxd):
    from ..config import ConfigError

    spacing = float(dvxd) * P.KM_PER_DEG  # dvxd: the spacing in degrees to 3 digits (project.grid)
    if size < 0.99 * 2 * spacing:  # at the nodes x = n h, sin(pi x / s) is 0 for s = h, aliased for s < 2h
        raise ConfigError(
            "lant checker --size %g km: at least twice the grid spacing of lant inv (%.3g km)" % (size, spacing)
        )


def true_pattern(g, z, size, amp, line=None, flip=None):
    """The checkerboard [ny, nx] (project.checker_pattern) and its sign at each depth z: zero at the nodes the
    inversion keeps fixed, the outer boundary and the half-space (their perturbation cannot be recovered)."""
    check_size(size, g["dvxd"])
    pattern = P.checker_pattern(g, size, amp, line)
    pattern[[0, -1], :] = pattern[:, [0, -1]] = 0.0
    sign = np.ones(len(z)) if flip is None else np.where(z < float(flip), 1.0, -1.0)
    sign[-1] = 0.0
    return pattern, sign


def model_rows(pdir, z, vs1d):
    """lon, lat, depth, true and recovered dVs (% of the starting model z, vs1d) and DWS of the inverted nodes."""
    true = np.loadtxt(os.path.join(pdir, "Vs_model.real"), ndmin=2)
    syn = np.loadtxt(os.path.join(pdir, "DSurfTomo.inSyn.dat"), ndmin=2)
    dws = np.loadtxt(os.path.join(pdir, "dws.txt"), ndmin=2)[:, 3]
    b = np.interp(syn[:, 2], z, vs1d)
    return np.c_[syn[:, :3], 100 * (true[:, 3] / b - 1), 100 * (syn[:, 3] / b - 1), dws]


def recovery(m):
    """Per depth of the model_rows m: nodes with data, correlation and slope of recovered on true dVs."""
    rows = []
    for zk in np.unique(np.round(m[:, 2], 4)):
        k = (np.abs(m[:, 2] - zk) < 1e-4) & (m[:, 5] > 0)
        x, y = m[k, 3], m[k, 4]
        if k.sum() < 3 or np.std(x) == 0:
            rows.append((zk, int(k.sum()), np.nan, np.nan))
            continue
        rows.append((zk, int(k.sum()), float(np.corrcoef(x, y)[0, 1]), float(np.dot(x, y) / np.dot(x, x))))
    return np.array(rows)
