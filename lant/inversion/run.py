"""Step 4 (lant inv): 1-D starting model and 3-D direct inversion of the travel times.

  0. data: inv.data = phase (the phase travel times), group (the group travel times) or both; within inv.band_hz;
  1. average curves: the median velocity of each inversion period over the pairs (the measured frequencies on every
     fifth point of the 1-2-5 measurement grid, project.INV_EVERY; a period needs max(5, min(50, a quarter of the
     pairs)) pairs, in the average curves and in the 3-D inversion);
  2. depth nodes (inv.depths_km, or the rule of start_model.depth_nodes) and the 1-D starting model (inv.
     start_model_file, or the 1-D inversion of the average curves, start_model.invert1d); wavelengths are taken
     from the phase velocities, or from the group velocities when only these are used (velocity x period);
  3. grid: inv.grid_km, or the median wavelength of all measured values / 3 rounded down to 1, 1.5, 2, 3, 4, 5,
     7.5 x 10^k (lateral resolution of surface-wave tomography is about a wavelength; at least three nodes sample it);
  4. the 3-D inversion (Fang et al. 2015, DSurfTomo's method in Python, lant.inversion.dsurf_main): every iteration
     traces the rays in the current model (fast marching), computes the depth kernels, gives Huber weights to the relative
     travel-time residuals further than inv.outlier_mad x 1.4826 MAD from the median of their period (phase and
     group apart), and solves for the update with smoothing (inv.weight) and damping (inv.damping) of the relative
     perturbation of the model itself (lant.inversion.model_regularization).

Results in OUTPUT/4_inv/data (the figures in OUTPUT/4_inv/figures):
  dsurftomo/          the DSurfTomo project (surfdata.dat, DSurfTomo.in, MOD) and its final outputs (log,
                      residuals, final model, DWS); the same files run with the original DSurfTomo once
                      weight, damp and threshold of DSurfTomo.in are set on its scale (they hold lant's)
  start_model.csv     depth, Vs of the starting model
  start_fit.csv       period, velocity, pairs, median velocity, and starting-model prediction
  vs_model.csv        lon, lat, depth, Vs, dVs (% of the starting model), DWS (data sensitivity; 0: no data); the
                      last depth is the fixed half-space
  residuals.csv       per period and velocity: travel times, kept, rms (start/final, of the travel times kept for
                      both), variance reduction, relative rms
"""

import os
import shutil

import numpy as np

from .. import resources
from ..geo import ROUND, nice_number, round_step
from ..step import Step, need
from . import project as P
from . import start_model as S

DIR = "4_inv"
PROJECT = "dsurftomo"


def read_table(path, text=("sta1", "sta2")):
    """A CSV table of lant with a header line -> structured array, at least 1-D: the columns text as text, the
    others as numbers, an empty cell (a rejected c or U, no prediction) NaN.  (dtype=None would read a column without
    any value as False, which passes np.isfinite, and one row as a 0-d array.)"""
    with open(path) as fh:
        names = fh.readline().strip().split(",")
    dtype = [(n, "U64" if n in text else float) for n in names]
    return np.genfromtxt(path, delimiter=",", skip_header=1, dtype=dtype, encoding="utf-8", ndmin=1)


def min_pairs(n_pairs):
    return int(max(5, min(50, n_pairs // 4)))


def run(cfg):
    from .. import config as C

    C.check_inv(cfg)
    disp = need(cfg, "3_disp", "dispersion.csv")
    if cfg["data"]["array"] == "areal":  # stations on a line have no hull for the maps: say so before the inversion
        from .. import stations
        from ..plotting import maps

        sta = stations.used(cfg)
        maps.hull_ring([s["lon"] for s in sta.values()], [s["lat"] for s in sta.values()])
    with Step(cfg, DIR, ["data", "inv", "cores"]) as step:
        constants(step)
        inv = dict(cfg["inv"])
        n_cores, how = resources.cores(cfg["cores"])
        step.say("cores: %d (%s)" % (n_cores, how))
        tab = read_table(disp)
        if inv["band_hz"] is not None:
            lo, hi = (float(f) for f in inv["band_hz"])
            tab = tab[(tab["frequency_hz"] >= lo) & (tab["frequency_hz"] <= hi)]
            step.say("inv.band_hz: the measurements at %g-%g Hz" % (lo, hi))
        if tab.size == 0:
            raise RuntimeError("%s has no accepted measurement%s" % (disp, " in inv.band_hz" * bool(inv["band_hz"])))
        all_kinds = P.kinds(inv["data"])
        all_pairs = len({(r["lat1"], r["lon1"], r["lat2"], r["lon2"]) for r in tab}) if tab.size else 0
        need_pairs = step.derive(
            "pairs per period, at least", min_pairs(all_pairs), "max(5, min(50, pairs / 4)) of %d pairs" % all_pairs
        )
        avgs, used = {}, {}
        for kind in all_kinds:
            col = tab[P.KINDS[kind][0]]
            ok_k = np.isfinite(col)
            if not ok_k.any():
                raise RuntimeError("no %s-velocity measurements in %s" % (kind, disp))
            full_avg = S.average_curve(np.round(tab["period_s"][ok_k], 6), col[ok_k], need_pairs)
            if not len(full_avg):
                raise RuntimeError("no %s-velocity period has %d pairs" % (kind, need_pairs))
            inv_f = P.inversion_freqs(1.0 / full_avg[:, 0], P.INV_EVERY)
            inv_t = {round(float(1.0 / f), 6) for f in inv_f}
            keep_rows = np.array([round(float(t), 6) in inv_t for t in full_avg[:, 0]])
            avgs[kind] = full_avg[keep_rows]
            used[kind] = {round(float(t), 6) for t in avgs[kind][:, 0]}
        recs, periods, merged = P.records(tab, inv["data"], used)
        if merged:
            step.say(
                "  stations at the same place: %d velocities averaged with those of another pair between the same "
                "two places (DSurfTomo knows a station by its coordinates)" % merged
            )
        for kind, ps in periods.items():
            if len(ps) < 2:
                raise RuntimeError(
                    "fewer than 2 %s-velocity periods of the inversion grid have %d pairs" % (kind, need_pairs)
                )
            step.say(
                "%s velocity: %d periods %.4g-%.4g Hz (%.4g-%.4g s, %d-th of 1-2-5 grid anchored at both ends)"
                % (kind, len(ps), 1 / ps[-1], 1 / ps[0], ps[0], ps[-1], P.INV_EVERY)
            )
        step.say(
            "%d pairs, %d travel times (inv.data = %s)" % (len(recs), sum(len(r["values"]) for r in recs), inv["data"])
        )
        if sum(len(a) for a in avgs.values()) < 3:
            raise RuntimeError(
                "only %d periods have %d pairs: too few for a 1-D model"
                % (sum(len(a) for a in avgs.values()), need_pairs)
            )
        step.say("average curves: median over the pairs, periods with >= %d pairs" % need_pairs)
        lam_kind = "phase" if "phase" in avgs and len(avgs["phase"]) else "group"
        if inv["depths_km"] is not None:
            z = np.array(inv["depths_km"], float)
        else:
            z = np.array(
                step.derive(
                    "inv.depths_km",
                    [round(float(v), 3) for v in S.depth_nodes(avgs[lam_kind])],
                    "from 0 in steps of max(shortest wavelength / 4, depth / 4) to the first node past "
                    "half the longest wavelength (the last node: fixed half-space), at round depths (first step "
                    "1, 2 or 5 x 10^k km, then 1, 1.5, 2, 3, 4, 5, 7.5 x 10^k km); wavelengths from the %s velocities"
                    % lam_kind,
                )
            )
        if inv["start_model_file"]:
            mz, mv = S.read_node_model(inv["start_model_file"])
            if z[-1] > mz[-1] + 1e-6:
                raise RuntimeError("inv.start_model_file ends at %.3f km; the nodes reach %.3f km" % (mz[-1], z[-1]))
            vs = np.interp(z, mz, mv)
            step.say("starting model: %s interpolated to the nodes" % inv["start_model_file"])
            with open(step.path("start_fit.csv"), "w") as fh:
                fh.write("period_s,velocity,pairs,v_average_kms,v_start_model_kms\n")
                for kind, a in avgs.items():
                    for t, v, n in a:
                        fh.write("%.6f,%s,%d,%.5f,\n" % (t, kind, n, v))
        else:
            step.say("starting model: 1-D inversion of the average curve%s" % ("s" if len(avgs) > 1 else ""))
            T = np.concatenate([a[:, 0] for a in avgs.values()])
            d = np.concatenate([a[:, 1] for a in avgs.values()])
            npairs = np.concatenate([a[:, 2] for a in avgs.values()])
            grp = np.concatenate([np.full(len(a), kind == "group") for kind, a in avgs.items()])
            vs, pred, _ = S.invert1d(T, d, z, log=step.say, group=grp, vp_vs=P.vp_vs(cfg))
            with open(step.path("start_fit.csv"), "w") as fh:
                fh.write("period_s,velocity,pairs,v_average_kms,v_start_model_kms\n")
                for t, g_, n, a, b in zip(T, grp, npairs, d, pred):
                    fh.write("%.6f,%s,%d,%.5f,%.5f\n" % (t, "group" if g_ else "phase", n, a, b))
            step.number("1-D fit rms (km/s)", round(float(np.sqrt(np.mean((d - pred) ** 2))), 4))
            step.number("1-D relative fit rms (%)", round(100 * float(np.sqrt(np.mean(((d - pred) / d) ** 2))), 3))
        np.savetxt(step.path("start_model.csv"), np.c_[z, vs], fmt="%.4f,%.5f", header="depth_km,vs_kms", comments="")
        if inv["grid_km"] is not None:
            spacing = float(inv["grid_km"])
        else:
            col = tab[P.KINDS[lam_kind][0]]  # every measured frequency, not only the periods used: independent
            ok = np.isfinite(col)  # of the inversion grid
            lam = float(np.median(col[ok] * tab["period_s"][ok]))
            spacing = step.derive(
                "inv.grid_km",
                nice_number(lam / 3, "down", ROUND),
                "median wavelength of all measured values %.4g km / 3, rounded down to 1, 1.5, 2, 3, 4, 5, 7.5 x 10^k "
                "(at least three nodes per wavelength)" % lam,
            )
        inv["vs_min"] = (
            inv["vs_min_kms"]
            if inv["vs_min_kms"] is not None
            else step.derive(
                "inv.vs_min_kms",
                round_step(0.6 * float(vs.min()), "down"),
                "0.6 x the slowest Vs of the starting model, rounded down",
            )
        )
        inv["vs_max"] = (
            inv["vs_max_kms"]
            if inv["vs_max_kms"] is not None
            else step.derive(
                "inv.vs_max_kms",
                round_step(1.4 * float(vs.max()), "up"),
                "1.4 x the fastest Vs of the starting model, rounded up",
            )
        )
        if not inv["vs_min"] < inv["vs_max"]:  # one bound given, the other from the starting model
            raise C.ConfigError(
                "inv.vs_min_kms %g is not below inv.vs_max_kms %g" % (float(inv["vs_min"]), float(inv["vs_max"]))
            )
        pdir = step.path(PROJECT)
        if os.path.isdir(pdir):
            shutil.rmtree(pdir)
        os.makedirs(pdir)
        info = P.write_surfdata(recs, os.path.join(pdir, "surfdata.dat"))
        g = P.grid(info["stations"], spacing)
        P.write_control(os.path.join(pdir, "DSurfTomo.in"), g, len(z), info["nsrc"], inv, periods)
        P.write_model(os.path.join(pdir, "MOD"), z, vs, g)
        step.say(
            "grid: %d x %d nodes (latitude x longitude) every %.3g km, %d depth nodes; %d travel times"
            % (g["nx"], g["ny"], spacing, len(z), info["travel_times"])
        )
        n_inner = (g["nx"] - 2) * (g["ny"] - 2) * (len(z) - 1)
        if inv["grid_km"] is None and n_inner > 25000:
            step.say("  large automatic grid (%d nodes): set inv.grid_km explicitly if finer than needed" % n_inner)
        solve(pdir, n_cores, step, P.vp_vs(cfg))
        results(pdir, step.data, z, vs, step)
        from ..plotting import inv_figures

        inv_figures.make(cfg, step, pdir)


def constants(step):
    """The fixed constants of the inversion, in params.yaml (the values are those of the code)."""
    from . import dsurf_main

    for key, value, basis in (
        (
            "inversion frequencies",
            "every %d-th of the measurement grid" % P.INV_EVERY,
            "1, 1.5, 2, 3, 4, 5, 7.5 x 10^k Hz: "
            "nearly independent values for Gaussian filters of alpha 5 (project.INV_EVERY)",
        ),
        (
            "1-D starting model: smoothing",
            S.SMOOTH,
            "RMS relative velocity misfit per unit of the pseudo-Huber depth gradient of ln Vs (start_model.SMOOTH)",
        ),
        ("1-D starting model: damping", S.DAMP, "damping of each Gauss-Newton step (start_model.DAMP)"),
        (
            "1-D starting model: iterations",
            S.ITERATIONS,
            "at most; stops when no step changes ln Vs by more than %g" % S.CONVERGED,
        ),
        ("1-D starting model: largest step", S.MAX_STEP, "of ln Vs per iteration (start_model.MAX_STEP)"),
        (
            "1-D starting model: initial Vs",
            "1.1 x the average velocity v at the depth v T / 3",
            "wavelength-depth approximation for initial models (Foti et al. 2018)",
        ),
        ("sublayers per node interval", S.MINTHK, "depth kernels; DSurfTomo's manual default (range 2-5)"),
        ("largest Vs change per iteration (km/s)", float(dsurf_main.MAX_STEP), "DSurfTomo main.f90 lines 521-526"),
        ("grid margin (cells)", P.MARGIN_CELLS, "inner nodes beyond the stations on each side (project.MARGIN_CELLS)"),
    ):
        step.constant(key, value, basis)


def solve(pdir, n_cores, step, vp_vs=0.0):
    from . import dsurf_main

    step.say("3-D inversion (%d threads); DSurfTomo's own log: %s/DSurfTomo.in.log" % (n_cores, PROJECT))
    timings = dsurf_main.run(
        pdir,
        "DSurfTomo.in",
        n_cores,
        dws_file="dws.txt",
        screen=Progress(step.say),
        write_iterations=False,
        vp_vs=vp_vs,
    )
    step.number("iterations", len(timings))
    step.number("travel times downweighted in the last iteration", timings[-1]["downweighted"])
    step.number(
        "time per iteration, median (s)",
        {
            name: round(float(np.median([t[k] for t in timings])), 1)
            for name, k in (("depth kernels", "senk"), ("travel times", "traveltime"), ("solve", "lsmr"))
        },
    )
    step.number(
        "LSMR iterations", [min(t["lsmr_iterations"] for t in timings), max(t["lsmr_iterations"] for t in timings)]
    )
    from .dsurf_main import LSMR_NOT_CONVERGED

    step.number("iterations whose LSMR did not converge", sum(t["lsmr_istop"] in LSMR_NOT_CONVERGED for t in timings))


class Progress:
    """Screen of dsurf_main for lant: the stages of every iteration (depth kernels and rays, solution) and its
    residuals (the full screen output is in DSurfTomo.in.log)."""

    def __init__(self, say):
        self.say, self.buf, self.it = say, "", 0

    def write(self, text):
        self.buf += text
        while "\n" in self.buf:
            line, self.buf = self.buf.split("\n", 1)
            if "computing sensitivity matrix" in line:
                self.it += 1
                self.say("  iteration %d: depth kernels and ray tracing" % self.it)
            elif "solving the linear system" in line:
                self.say("  iteration %d: solving the linear system (LSMR)" % self.it)
            elif "forward modelling of the final model" in line:
                self.say("  final model: depth kernels and ray tracing")
            elif line.startswith(" final model:"):
                mean, std = line.split(":")[2].split()[:2]
                self.say("  final model: residuals after weighting, mean %s, standard deviation %s" % (mean, std))
            elif "LSMR stopped before converging" in line:
                self.say("  iteration %d:%s" % (self.it, line))
            elif "th iteration" in line:  # counted above (DSurfTomo's I2 prints ** from the 100th)
                pass
            elif "rms of residual" in line:
                mean, std = line.split(":")[1].split()[:2]
                self.say(
                    "  iteration %d: residuals after weighting, mean %s, standard deviation %s" % (self.it, mean, std)
                )

    def flush(self):
        pass


def model_table(pdir, name):
    """Inverted model (lon lat depth Vs) and the DWS of its nodes."""
    a = np.loadtxt(os.path.join(pdir, name), ndmin=2)[:, :4]
    dws = (
        np.loadtxt(os.path.join(pdir, "dws.txt"), ndmin=2)[:, 3]
        if os.path.exists(os.path.join(pdir, "dws.txt"))
        else np.full(len(a), np.nan)
    )
    return a, dws


def residual_table(pdir):
    """Per period: travel times, kept by the rejection for the final model, rms (start/final) and variance reduction
    (%) of the travel times kept for both models, rel rms (%) and robust standard deviation of those kept for the
    final model."""
    from . import dsurf_input

    pr = dsurf_input.read_project(pdir)
    per = pr.measurements.row_periods()
    first = np.loadtxt(os.path.join(pdir, "residualFirst.dat"), ndmin=2)
    last = np.loadtxt(os.path.join(pdir, "residualLast.dat"), ndmin=2)
    rows = []
    nrc = len(pr.control.periods_rc)
    for k, t in enumerate(pr.control.periods_all, start=1):
        m = per == k
        k1, both = m & (last[:, 5] > 0), m & kept_both(first, last)
        r1 = last[k1, 2] - last[k1, 1]
        rms0, rms1 = _rms(first[both, 2] - first[both, 1]), _rms(last[both, 2] - last[both, 1])
        vr = 100.0 * (1.0 - (rms1 / rms0) ** 2) if np.isfinite(rms0) and rms0 > 0 and np.isfinite(rms1) else np.nan
        rel1 = 100.0 * _rms(r1 / np.maximum(last[k1, 2], 1e-9)) if r1.size else np.nan
        rows.append(
            (
                t,
                int(k > nrc),
                int(m.sum()),
                int(k1.sum()),
                rms0,
                rms1,
                vr,
                rel1,
                1.4826 * float(np.median(np.abs(r1 - np.median(r1)))) if r1.size else np.nan,
            )
        )
    return np.array(rows), first, last


def kept_both(first, last):
    """The travel times kept by the rejection for the starting and for the final model: the fit of both is compared
    on the same data."""
    return (first[:, 5] > 0) & (last[:, 5] > 0)


def _rms(r):
    return float(np.sqrt(np.mean(r**2))) if r.size else np.nan


def with_half_space(pdir, a, dws):
    """The inverted nodes (DSurfTomo's model file: all depths but the last) and below them the fixed half-space of
    MOD at the last depth node (DWS 0): the whole layered model, which a 3-D reference (disp.reference_file) reads
    back as such; without it the deepest inverted layer would be taken as the half-space."""
    from . import dsurf_input

    c = dsurf_input.read_control(os.path.join(pdir, "DSurfTomo.in"))
    depths, mod = dsurf_input.read_model(os.path.join(pdir, "MOD"), c.nx, c.ny, c.nz)
    n = (c.nx - 2) * (c.ny - 2)  # nodes per depth, in the order of model_lines (longitude, then latitude)
    half = np.c_[a[-n:, :2], np.full(n, round(float(depths[-1]), 5)), mod[-1, 1:-1, 1:-1].ravel()]
    return np.r_[a, half], np.r_[dws, np.zeros(n)]


def results(pdir, out, z, vs, step):
    a, dws = with_half_space(pdir, *model_table(pdir, "DSurfTomo.inMeasure.dat"))
    base = np.interp(a[:, 2], z, vs)
    np.savetxt(
        os.path.join(out, "vs_model.csv"),
        np.c_[a, 100 * (a[:, 3] / base - 1), dws],
        fmt=("%.6f", "%.6f", "%.4f", "%.5f", "%.3f", "%.6g"),
        delimiter=",",
        header="lon,lat,depth_km,vs_kms,dvs_percent,dws",
        comments="",
    )
    rows, first, last = residual_table(pdir)
    with open(os.path.join(out, "residuals.csv"), "w") as fh:
        fh.write(
            "period_s,velocity,travel_times,kept_final,rms_start_s,rms_final_s,"
            "var_reduction_pct,rms_rel_final_pct,robust_sd_final_s\n"
        )
        for r in rows:
            fh.write("%.6f,%s,%d,%d,%.6f,%.6f,%.1f,%.2f,%.6f\n" % (r[0], "group" if r[1] else "phase", *r[2:]))
            if np.isfinite(r[6]) and r[6] < 0:
                step.say(
                    "  note: %.4g s (%d pairs) final rms %.1f ms > start %.1f ms" % (r[0], r[2], 1e3 * r[5], 1e3 * r[4])
                )
    both, k1 = kept_both(first, last), last[:, 5] > 0
    rms0 = _rms(first[both, 2] - first[both, 1])
    rms1 = _rms(last[both, 2] - last[both, 1])
    vr = 100.0 * (1.0 - (rms1 / rms0) ** 2) if rms0 > 0 else np.nan
    rel1 = 100.0 * _rms((last[k1, 2] - last[k1, 1]) / np.maximum(last[k1, 2], 1e-9))
    rms0_all = _rms(first[:, 2] - first[:, 1])
    rms1_all = _rms(last[:, 2] - last[:, 1])
    step.number("travel times", int(len(last)))
    step.number("rms residual of the starting model (s)", round(rms0, 5))
    step.number("rms residual of the final model (s)", round(rms1, 5))
    step.number("variance reduction (kept, %)", round(vr, 1))
    step.number("relative rms residual of the final model (kept, %)", round(rel1, 2))
    step.number("rms residual of all travel times, start-final (s)", [round(rms0_all, 5), round(rms1_all, 5)])
    v = a[a[:, 2] < a[:, 2].max(), 3]  # the inverted nodes, without the fixed half-space
    step.number("Vs range of the model (km/s)", [round(float(v.min()), 3), round(float(v.max()), 3)])
