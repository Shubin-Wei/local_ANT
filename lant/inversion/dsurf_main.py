"""DSurfTomo's main program in Python: the iterative inversion around the compatible forward.

Follows main.f90 of DSurfTomo a651faf (MIT; Fang et al. 2015) for Rayleigh phase
velocities, in the same precision (REAL where the Fortran declares REAL, real*8
periods), except where lant 2.0.1 changes the method on purpose: steps 4, 6, 7a,
7c, 7f and 7g below (marked "lant").  Steps, with their main.f90 lines:

1. Banner on the screen (111-117); input file from the first argument, else
   asked for on stdin with DSurfTomo.in as default (120-132).
2. DSurfTomo.in (134-210): data file, grid, weight0/damp, minthk, velocity
   bounds, maxiter, spfra, the four period lists, ifsyn, noiselevel,
   threshold0 (``dsurf_input.read_control``); the log file ``<input>.log`` and
   its header (155-207). Rayleigh phase and group velocities (kmaxLc = kmaxLg = 0).
3. Measurements (217-285): grouping by period block, colatitude/longitude in
   radians, delsph distance and obst = dist / velocity, file order
   (``dsurf_input.read_measurements``; lant: positions in double precision).
4. Allocation (286-309): maxvp = (nx-2)(ny-2)(nz-1).  lant: no sparse
   reserve (maxnar = spfra x ...): the arrays are sized from the data; the
   spfra line of DSurfTomo.in is read and not used.
5. MOD (314-323): nz depths, then nz x ny records of nx Vs.
6. Synthetic test, ifsyn = 1 (326-343 and CalSurfG.f90 ``synthetic``):
   MOD.true without depth record; phase velocities of the true model
   (caldespersion) written to velmap2dRc.dat at the nodes of their
   coordinates (lant; the Fortran's index ``pvRc((j+1)*nx+i+1)`` labels each
   value with the node one row of longitude before it); then the receiver times of every CalSurfG row, on a
   propagation grid diced 5 x 5 instead of 8 x 8 (gdx = gdz = 5), replace
   obst in CalSurfG order: obst = t + t * gaussian() * noiselevel. gaussian()
   draws from gfortran's random_number; that stream is NOT reproduced here
   (a Marsaglia polar draw from numpy's generator with seed 0 is used), so only
   noiselevel = 0 gives native's data.  lant: with a file NOISE_FILE in the
   project (period s, standard deviation s per line) the noise is that
   standard deviation of the row's period instead, obst = t + gaussian() x
   sigma(period), the same draws (``synthetic_data``).
7. Iterations 1..maxiter (348-546):
   a. CalSurfG (355-359): depth kernels of the current model, receiver times
      dsyn (CalSurfG order) and the rows of G (``dsurf_forward.forward``); lant:
      the kernels as the derivative along the Brocher relation, and only for
      the columns the rays touch (``dsurf_kernels.LazyKernels``; the same G);
   b. cbst = obst - dsyn index by index (361-363);
   c. lant: residuals relative to the observed time, (obst - dsyn) / obst, and
      Huber weights of those further than threshold0 x 1.4826 MAD from their
      median, per period (``dsurf_system.huber_weights``; DSurfTomo: weight 0
      outside threshold0 x [q25, q75] of the signed residuals); row and residual
      multiplied by the weight, the row also divided by obst (365-380);
   d. DWS maximum and average to the log (382-393);
   e. residualFirst.dat (iteration 1) and residualLast.dat (last iteration):
      dist, dsyn, obst, dsyn*w, obst*w, w, list-directed (396-411);
   f. lant: data rows divided by sqrt(sum of the squared weights); smoothing
      rows (horizontal first differences and vertical slope changes x 0.5)
      of the model itself as a relative perturbation, (m + dv - m0) / m0, as a
      mean over the parameters; damping rows of the same with the damp of
      DSurfTomo.in, also as a mean (``model_regularization``; DSurfTomo: smoothing
      of dv, faces only 2 x weight on the diagonal, 414-462);
   g. lant: LSMR in double precision on the column-scaled matrix, the tolerances and iteration limit of its
      authors, no damping (``least_squares``; DSurfTomo: LSMR in REAL, damp, atol = btol = 1e-6, conlim = 100,
      itnlim = 400, localSize = 10, 469-489);
   h. mean, std and rms of the weighted residuals of this iteration's
      starting model, screen and log (491-516), min/max of dv (513-516);
   i. dv clipped to +/-0.5 km/s, added to the interior Vs above the last
      depth, Vs clipped to [Minvel, Maxvel] (518-532);
   j. ``<input>Measure.dat.iterNNN`` (534-543).
8. Final model (550-592): ``<input>Measure.dat``, or for ifsyn = 1
   Vs_model.real (true) and ``<input>Syn.dat`` (inverted); closing messages.

Added for lant, off unless asked for (``run(dws_file=...)``): the DWS of every
node in the last iteration (the column sums of step 7d), in the node order of
the model file, so that lant can tell which nodes have nonzero post-rejection data sensitivity.

Not reproduced: the boundary-ray warning that CalSurfG prints after each source
once a ray has touched the model edge (screen only), Love data, and gfortran's
random stream (step 6).  Corrected (lant): velmap2dRc.dat (ifsyn = 1) is
written at the nodes of its coordinates (the Fortran's index is one node off
in longitude); the rms of the iteration line is over the kept rows only (the
Fortran divides by all rows, the rejected ones counted as zero residuals).

Depth kernels come from ``dsurf_kernels`` (DSurfTomo's own surfdisp96 and
depthkernel, ported in ``dsurf_disp96``) unless ``kernels`` supplies a function
of the model (the same Kernels arrays), e.g. for a comparison.
"""

import argparse
import math
import sys
import time
from functools import partial
from pathlib import Path

import numba
import numpy as np

from . import dsurf_format as fmt
from . import dsurf_input, dsurf_kernels, dsurf_system
from .dsurf_forward import SYNTHETIC_DICING, forward
from .least_squares import solve
from .model_regularization import Regularization, smoothing_scale

F = np.float32
# main.f90 lines 521-526: largest velocity change per iteration, km/s.
MAX_STEP = F(0.5)
# Seed of the stand-in noise generator (step 6); not gfortran's stream.
NOISE_SEED = 0
# lant: noise of the synthetic travel times per period, in seconds (lines "period_s sigma_s"); see synthetic_data.
NOISE_FILE = "noise_seconds.txt"


class Output:
    """Screen (stdout, flushed per line, as GFORTRAN_UNBUFFERED_ALL would) and the log file."""

    def __init__(self, log_path, screen):
        self.log = open(log_path, "w")
        self.screen = screen

    def say(self, *lines):
        for line in lines:
            self.screen.write(line + "\n")
        self.screen.flush()

    def write(self, *lines):
        for line in lines:
            self.log.write(line + "\n")
        self.log.flush()

    def close(self):
        self.log.close()


def _periods(values):
    """'(50f7.2)' with format reversion every 50 values."""
    v = list(values)
    return [fmt.fixed_record(v[i : i + 50], 7, 2) for i in range(0, max(len(v), 1), 50)]


def _header(out, c):
    grid = [
        " model origin:latitude,longitue",
        fmt.fixed_record((c.goxd, c.gozd), 10, 5),
        " grid spacing:latitude,longitue",
        fmt.fixed_record((c.dvxd, c.dvzd), 10, 5),
        " model dimension:nx,ny,nz",
        "".join(fmt.integer(v, 5) for v in (c.nx, c.ny, c.nz)),
    ]
    out.say(*grid)
    out.write(
        "",
        "                          S U R F  T O M O",
        " Python port in local_ANT of DSurfTomo (Fang et al. 2015); report problems of this port to local_ANT",
        "",
        *grid,
    )
    for title, periods in (
        (" Rayleigh wave phase velocity used,periods:(s)", c.periods_rc),
        (" Rayleigh wave group velocity used,periods:(s)", c.periods_rg),
    ):
        if len(periods):
            out.say(title, *_periods(periods))
            out.write(title, *_periods(periods))


def model_lines(c, depths, vs):
    """'(5f10.5)' rows lon, lat, depth, Vs of the interior nodes above the last depth (main.f90 536-542)."""
    nz, ny, nx = vs.shape
    lines = []
    for k in range(nz - 1):
        for j in range(ny - 2):
            lon = F(c.gozd) + F(j) * F(c.dvzd)
            for i in range(nx - 2):
                lat = F(c.goxd) - F(i) * F(c.dvxd)
                lines.append(fmt.fixed_record((lon, lat, depths[k], vs[k, j + 1, i + 1]), 10, 5))
    return lines


def _dws_file(path, c, depths, norm):
    """lon, lat, depth and DWS of every updated node, in the order of model_lines."""
    nvz, nvx = c.ny - 2, c.nx - 2
    k, j, i = np.meshgrid(np.arange(c.nz - 1), np.arange(nvz), np.arange(nvx), indexing="ij")
    lon = F(c.gozd) + j.ravel().astype(F) * F(c.dvzd)
    lat = F(c.goxd) - i.ravel().astype(F) * F(c.dvxd)
    rows = np.c_[lon, lat, np.asarray(depths, F)[k.ravel()], norm]
    np.savetxt(path, rows, fmt=("%10.5f", "%10.5f", "%10.5f", "%14.6e"), header="lon lat depth_km DWS")


def _write_lines(path, lines):
    Path(path).write_text("".join(line + "\n" for line in lines))


def _residual_file(path, dist, dsyn, obst, weight):
    rows = zip(dist, dsyn, obst, dsyn * weight, obst * weight, weight)
    _write_lines(path, (fmt.list_record(*r) for r in rows))


def _gaussian(rng):
    """gaussian.f90's Marsaglia polar method in REAL (stand-in for gfortran's random_number)."""
    w = F(2.0)
    while w >= F(1.0):
        x1 = F(2.0) * F(rng.random()) - F(1.0)
        x2 = F(2.0) * F(rng.random()) - F(1.0)
        w = x1 * x1 + x2 * x2
    w = F(((F(-2.0) * F(math.log(w))) / w) ** F(0.5))
    return x1 * w


def _velmap(path, c, phase):
    nz_periods, ny, nx = phase.shape
    lines = []
    for k in range(len(c.periods_rc)):  # the phase velocities only, as CalSurfG's velmap2dRc.dat
        for j in range(1, ny - 1):
            lon = F(c.gozd) + F(j - 1) * F(c.dvzd)
            for i in range(1, nx - 1):
                lat = F(c.goxd) - F(i - 1) * F(c.dvxd)
                # lant: the node of the label, (j+1, i+1) 1-based (longitude, latitude); the Fortran's
                # pvRc((j+1)*nx+i+1, k) takes the longitude one node further, (j+2, i+1)
                # lant: columns apart (CalSurfG's 5f8.4 runs -100.1234 into ******** and joins lon to a lat < 0)
                lines.append(" ".join(fmt.fixed(v, 9, 4) for v in (lon, lat, c.periods_rc[k], phase[k, j, i])))
    _write_lines(path, lines)


def read_noise(path, c):
    """NOISE_FILE (lines "period_s kind sd_s", kind 0 phase, 1 group; or "period_s sd_s" for phase) -> standard
    deviation (s) for each period block of DSurfTomo.in (the nearest listed period of that kind within 0.1 %)."""
    a = np.atleast_2d(np.loadtxt(path, comments="#"))
    if a.shape[1] == 2:
        a = np.c_[a[:, 0], np.zeros(len(a)), a[:, 1]]
    nrc = len(c.periods_rc)
    out = np.zeros(c.kmax)
    for k, t in enumerate(c.periods_all):
        kind = int(k >= nrc)
        rows = np.where(a[:, 1] == kind)[0]
        i = rows[int(np.argmin(np.abs(a[rows, 0] - t)))] if rows.size else -1
        if i < 0 or abs(a[i, 0] - t) > 1e-3 * t:
            raise ValueError("%s has no noise for the %s period %g s" % (path, ("phase", "group")[kind], t))
        out[k] = a[i, 2]
    return out


def synthetic_data(project, true_vs, workers, directory, kernels=None, noise_file=None):
    """CalSurfG.f90 ``synthetic``: obst of every CalSurfG row from the true model (noise as step 6).

    kernels: the function of ``run``; its phase velocities replace caldespersion's (caldespersion and
    depthkernel compute them identically).  directory None: velmap2dRc.dat is not written.
    noise_file: lant's noise per period in seconds (NOISE_FILE) in place of noiselevel x the travel time.  The
    measurement error of a travel time is a phase error, which grows with the period and not with the path: on
    lant's areal synthetic example the residuals of the longer third of the paths of a period were half those of the
    shorter third, while DSurfTomo's noise (a fraction of the travel time) would make them 2.2 times larger.
    """
    c = project.control
    if kernels is None:
        phase = dsurf_kernels.phase_velocities(
            project.depths, true_vs, c.periods_all, c.minthk, workers, len(c.periods_rc)
        )
    else:
        phase = kernels(project.depths, true_vs).phase
    if directory is not None:
        _velmap(Path(directory) / "velmap2dRc.dat", c, phase)
    truth = dsurf_input.Project(c, project.measurements, project.depths, true_vs)
    kernels = dsurf_kernels.Kernels(phase, None)
    times = forward(truth, REAL_FORWARD, workers, kernels, derivatives=False, dicing=SYNTHETIC_DICING).times
    obst = project.measurements.observed.copy()
    rng = np.random.default_rng(NOISE_SEED)
    if noise_file is not None:
        sigma = read_noise(noise_file, c).astype(F)[project.measurements.row_periods() - 1]
        for i, t in enumerate(times):
            obst[i] = t + _gaussian(rng) * sigma[i]
        return obst
    noise = F(c.noiselevel)
    for i, t in enumerate(times):
        obst[i] = t + t * _gaussian(rng) * noise
    return obst


def _set_threads(workers):
    numba.set_num_threads(max(1, min(workers, numba.config.NUMBA_NUM_THREADS)))


def run(
    directory=".",
    inputfile="DSurfTomo.in",
    workers=1,
    kernels=None,
    screen=None,
    dws_file=None,
    write_iterations=True,
    vp_vs=0.0,
):
    """Run DSurfTomo's inversion in ``directory``; returns per-iteration seconds of each module.

    kernels: optional function (depths, vs) -> dsurf_kernels.Kernels used instead of dsurf_kernels.LazyKernels.
    vp_vs: Vp / Vs of the forward calculation (inv.vp_vs_ratio; 0: Brocher 2005 as DSurfTomo).
    dws_file: also write the DWS of every node in the last iteration to this file of ``directory``.
    The regularization is lant's (model_regularization: smoothing of the model itself, the data and model terms as
    means); the weighting is lant's (dsurf_system.huber_weights).
    """
    directory = Path(directory)
    screen = sys.stdout if screen is None else screen  # at call time: the caller may have redirected it
    _set_threads(workers)
    # The native banner names its author as the contact for bugs; this port is not his program, so it says whose
    # it is instead (the rest of the log keeps DSurfTomo's layout).
    screen.write("\n                  DSurfTomo (v1.4), Python port in local_ANT\n")
    screen.write(" Problems of this port: report them to local_ANT, not to the author of DSurfTomo\n\n")
    if not (directory / inputfile).exists():
        raise SystemExit("unable to open the inputfile")
    c = dsurf_input.read_control(directory / inputfile)
    out = Output(directory / (inputfile + ".log"), screen)
    try:
        _header(out, c)
        if c.kmax_lc or c.kmax_lg:
            raise NotImplementedError("only Rayleigh waves (kmaxLc = kmaxLg = 0) are supported")
        m = dsurf_input.read_measurements(directory / c.datafile, c)
        dall = len(m.observed)
        maxvp = (c.nx - 2) * (c.ny - 2) * (c.nz - 1)
        out.say(" Number of all measurements" + fmt.integer(dall, 7))
        depths, vs = dsurf_input.read_model(directory / "MOD", c.nx, c.ny, c.nz)
        out.say(" grid points in depth direction:(km)", *_periods(depths))
        project = dsurf_input.Project(c, m, depths, vs)
        if kernels is None:  # partials only of the columns the rays touch (the same G)
            kernels = partial(
                dsurf_kernels.LazyKernels,
                periods=c.periods_all,
                minthk=c.minthk,
                workers=workers,
                nrc=len(c.periods_rc),
                vp_vs=vp_vs,
            )
        obst = m.observed
        true_vs = None
        if c.ifsyn == 1:
            out.say(" Synthetic Test Begin")
            true_vs = dsurf_input.read_true_model(directory / "MOD.true", c.nx, c.ny, c.nz)
            noise_file = directory / NOISE_FILE if (directory / NOISE_FILE).exists() else None
            obst = synthetic_data(project, true_vs, workers, directory, kernels, noise_file)
        h_scale = smoothing_scale(project)
        out.say(" horizontal smoothing over a third of the median wavelength: grid differences x %.3f" % h_scale)
        reg = Regularization(
            c.nx - 2,
            c.ny - 2,
            c.nz - 1,
            project.vs[:-1, 1:-1, 1:-1].copy(),
            c.weight,
            c.damp,
            depths=depths,
            h_scale=h_scale,
        )
        timings = [
            _iteration(
                out,
                directory,
                inputfile,
                project,
                obst,
                maxvp,
                it,
                workers,
                kernels,
                reg,
                write_iterations,
            )
            for it in range(1, c.maxiter + 1)
        ]
        _final_residuals(out, directory, project, obst, maxvp, workers, kernels, dws_file)
        _finish(out, directory, inputfile, project, true_vs)
    finally:
        out.close()
    return timings


# lant: the fast marching and the rays in double precision.  CalSurfG runs them in REAL; a REAL longitude in radians
# resolves about 1.5 m at 115 E, and on a uniform medium the REAL times were off by up to 0.92 % on 20 m nodes,
# 0.46 % on 50 m nodes, against 0.31 % in double precision; double costs 3-12 % more time.
REAL_FORWARD = np.float64

LSMR_NOT_CONVERGED = {  # scipy.sparse.linalg.lsmr istop (Fong & Saunders 2011); 0, 1, 2, 4, 5: a solution
    3: "the condition number reached conlim",
    6: "the condition number reached 1 / machine precision",
    7: "the iteration limit",
}


def _predict(project, obst, workers, kernels, seconds):
    """Travel times of the present model, the residuals kept by the rejection and the weighted sensitivities ->
    (dsyn, weight, residuals with the rejected ones 0, rows, cols, values)."""
    c, m = project.control, project.measurements
    start = time.perf_counter()
    k = kernels(project.depths, project.vs)
    seconds["senk"] = time.perf_counter() - start
    result = forward(project, REAL_FORWARD, workers, k)
    seconds["senk"] += getattr(k, "seconds", 0.0)
    seconds["traveltime"] = result.seconds["fields_and_rays"] + result.seconds["rows"]
    dsyn = np.zeros(len(obst), F)  # rows CalSurfG does not visit (a repeated period block) stay 0
    dsyn[: len(result.times)] = result.times
    per = m.row_periods()  # phase periods 1..kmaxRc, then the group periods
    obs_scale = np.maximum(obst.astype(np.float64), 1e-6)
    rel_res = ((obst - dsyn) / obs_scale).astype(F)
    weight, cbst = dsurf_system.huber_weights(rel_res, c.threshold, per, kinds=per > len(c.periods_rc))  # k: threshold
    g = result.jacobian
    rows = np.repeat(np.arange(g.shape[0]), np.diff(g.indptr))
    values = (g.data.astype(np.float64) * (weight[rows].astype(np.float64) / obs_scale[rows])).astype(F)
    return dsyn, weight, cbst, rows, g.indices.astype(np.int64), values


def _residual_numbers(cbst, weight):
    mean, std, rms = dsurf_system.residual_statistics(cbst[weight > 0])  # lant: the kept rows
    return fmt.fixed(mean * F(1000), 8, 1) + "ms " + fmt.fixed(F(1000) * std, 8, 2) + "ms " + fmt.fixed(rms, 8, 3)


def _final_residuals(out, directory, project, obst, maxvp, workers, kernels, dws_file):
    """residualLast.dat and the DWS of the model the inversion delivers, after its last update.  main.f90 writes them
    in its last iteration, before that update: of the model one iteration earlier."""
    c, m = project.control, project.measurements
    out.say(" forward modelling of the final model...")
    dsyn, weight, cbst, _, cols, values = _predict(project, obst, workers, kernels, {})
    _residual_file(directory / "residualLast.dat", m.distance, dsyn, obst, weight)
    largest, average = dsurf_system.dws(cols, values, maxvp)
    out.write(fmt.list_record("Maximum and Average DWS values of the final model:", largest, average))
    if dws_file:
        _dws_file(directory / dws_file, c, project.depths, dsurf_system.dws_nodes(cols, values, maxvp))
    numbers = _residual_numbers((obst - dsyn) * weight, weight)
    out.say(" final model: mean,std_devs and rms of residual after weighting: " + numbers)
    out.write("final model: mean,std_devs and rms of residual: " + numbers)


def _iteration(out, directory, inputfile, project, obst, maxvp, it, workers, kernels, reg, write_iterations):
    c, m = project.control, project.measurements
    dall = len(obst)
    seconds = {}
    kind = "phase and group" if c.kmax_rg and len(c.periods_rc) else "group" if c.kmax_rg else "phase"
    out.say(" computing sensitivity matrix...", " Rayleigh wave %s velocity depth kernel" % kind)
    dsyn, weight, cbst, rows, cols, values = _predict(project, obst, workers, kernels, seconds)
    start = time.perf_counter()
    largest, average = dsurf_system.dws(cols, values, maxvp)
    out.write(fmt.list_record("Maximum and Average DWS values:", largest, average))
    if it == 1:
        _residual_file(directory / "residualFirst.dat", m.distance, dsyn, obst, weight)
    # data rows per effective datum (1/sqrt(sum w^2)), smoothing of the model itself (model_regularization)
    scale = F(1.0 / math.sqrt(max(1.0, float(np.sum(weight.astype(np.float64) ** 2)))))
    r_rows, r_cols, r_values, r_rhs = reg.rows(project.vs[:-1, 1:-1, 1:-1], dall)
    rhs = np.r_[cbst * scale, r_rhs]
    seconds["assembly"] = time.perf_counter() - start
    out.say(" solving the linear system (LSMR)...")  # lant: a stage line between the rays and the result
    start = time.perf_counter()
    solution = solve(
        np.r_[rows, r_rows], np.r_[cols, r_cols], np.r_[values * scale, r_values], dall + reg.row_count(), maxvp, rhs
    )
    seconds["lsmr"] = time.perf_counter() - start
    seconds["lsmr_iterations"] = solution.itn
    seconds["lsmr_istop"] = int(solution.istop)
    if solution.istop in LSMR_NOT_CONVERGED:
        out.say(
            " LSMR stopped before converging after %d iterations: %s"
            % (solution.itn, LSMR_NOT_CONVERGED[solution.istop])
        )
    seconds["downweighted"] = int((weight < 1).sum())
    start = time.perf_counter()
    numbers = _residual_numbers((obst - dsyn) * weight, weight)
    dv = solution.x.astype(F)
    variation = fmt.fixed(dv.min(), 7, 4) + fmt.fixed(dv.max(), 7, 4)
    out.say(fmt.integer(it, 2) + "th iteration...", " mean,std_devs and rms of residual after weighting: " + numbers)
    out.write(fmt.integer(it, 2) + "th iteration...", "mean,std_devs and rms of residual: " + numbers)
    out.say(" min and max velocity variation " + variation)
    out.write("min and max velocity variation " + variation)
    step = np.clip(dv, -MAX_STEP, MAX_STEP).reshape(c.nz - 1, c.ny - 2, c.nx - 2)
    inner = project.vs[:-1, 1:-1, 1:-1] + step
    project.vs[:-1, 1:-1, 1:-1] = np.minimum(np.maximum(inner, F(c.minvel)), F(c.maxvel))
    if write_iterations:
        _write_lines(
            directory / ("%sMeasure.dat.iter%03d" % (inputfile, it)), model_lines(c, project.depths, project.vs)
        )
    seconds["update"] = time.perf_counter() - start
    return seconds


def _finish(out, directory, inputfile, project, true_vs):
    c = project.control
    out.say(" Program finishes successfully")
    out.write(" Program finishes successfully")
    if true_vs is not None:
        syn = inputfile + "Syn.dat"
        _write_lines(directory / "Vs_model.real", model_lines(c, project.depths, true_vs))
        _write_lines(directory / syn, model_lines(c, project.depths, project.vs))
        lines = (
            " Output True velocity model to Vs_model.real",
            " Output inverted shear velocity model to " + syn.ljust(100),
        )
    else:
        name = inputfile + "Measure.dat"
        _write_lines(directory / name, model_lines(c, project.depths, project.vs))
        lines = (" Output inverted shear velocity model to " + name.ljust(100),)
    out.say(*lines)
    out.write(*lines)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="DSurfTomo's inversion (main.f90) in Python, run in the current directory"
    )
    parser.add_argument("inputfile", nargs="?", help="control file (default: asked, DSurfTomo.in)")
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="threads for the depth kernels and travel times (default: lant's rule, 80 % of the idle cores)",
    )
    a = parser.parse_args(argv)
    inputfile = a.inputfile
    if inputfile is None:
        sys.stdout.write(" input file [DSurfTomo.in(default)]:\n")
        sys.stdout.flush()
        inputfile = sys.stdin.readline().strip()
        if len(inputfile) <= 1:
            inputfile = "DSurfTomo.in"
    if a.threads is None:
        from ..resources import cores

        a.threads, how = cores("auto")
        sys.stdout.write(" threads: %d (%s)\n" % (a.threads, how))
    if a.threads < 1:
        parser.error("--threads must be at least 1")
    run(".", inputfile, a.threads)


if __name__ == "__main__":
    main()
