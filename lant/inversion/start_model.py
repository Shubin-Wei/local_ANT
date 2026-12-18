"""1-D models: Rayleigh phase and group velocities of a node model, the average curves, depth nodes, and the 1-D
inversion that gives the starting model of the 3-D inversion.

Node model: Vs at depth nodes, linear in between, the last node a half-space (DSurfTomo's model; Fang et al. 2015);
Vp and density from Vs by Brocher (2005), as DSurfTomo does (Vp = inv.vp_vs_ratio x Vs when that is given).  The phase velocities come from DSurfTomo's own
surfdisp96 (lant.inversion.dsurf_disp96), so the starting model, the reference curve from a model, and the 3-D
inversion use one forward calculation.
"""

import numpy as np

MAX_PERIODS = 80  # NP of surfdisp96
MAX_LAYERS = 200  # NL of refineGrid2LayerMdl: every node interval becomes minthk + 1 sublayers
MINTHK = 3  # sublayers per node interval for the depth kernels (DSurfTomo's manual default; its range 2-5)


def phase_velocity(depths, vs, periods, minthk=MINTHK, igr=0, vp_vs=0.0):
    """Fundamental Rayleigh phase (igr = 0) or group (igr = 1) velocity (km/s) of the node model at the periods (s),
    in the order given; 0 where surfdisp96 finds no root.  vp_vs: dsurf_disp96.materials (0: Brocher)."""
    from .dsurf_disp96 import column_phase

    z = np.asarray(depths, np.float32)
    v = np.asarray(vs, np.float32)
    t = np.asarray(periods, np.float64)
    if z.ndim != 1 or z.shape != v.shape or z.size < 2 or z[0] != 0 or np.any(np.diff(z) <= 0):
        raise ValueError("a node model needs depths from 0, increasing, and one Vs per depth (at least two nodes)")
    if not (np.all(np.isfinite(v)) and np.all(v > 0) and np.all(t > 0)):
        raise ValueError("Vs and periods must be positive")
    if t.size > MAX_PERIODS:
        raise ValueError("at most %d periods at a time (surfdisp96)" % MAX_PERIODS)
    if (z.size - 1) * (minthk + 1) + 1 > MAX_LAYERS:
        raise ValueError("at most %d depth nodes (DSurfTomo's layer limit)" % ((MAX_LAYERS - 1) // (minthk + 1) + 1))
    order = np.argsort(t, kind="stable")  # surfdisp96 solves the periods in increasing order
    out = np.empty(t.size)
    out[order] = column_phase(z, v, np.float32(minthk), np.ascontiguousarray(t[order]), igr, vp_vs)
    return out


def velocity(depths, vs, periods, group, vp_vs=0.0):
    """Phase velocities where group is False, group velocities where it is True (in the order given)."""
    group = np.broadcast_to(np.asarray(group, bool), np.shape(periods))
    t = np.asarray(periods, float)
    out = np.empty(t.size)
    for igr in (0, 1):
        m = group == bool(igr)
        if m.any():
            out[m] = phase_velocity(depths, vs, t[m], igr=igr, vp_vs=vp_vs)
    return out


def read_node_model(path):
    """Two columns depth_km Vs_km/s, separated by blanks or commas, an optional header line (as lant inv's
    start_model.csv) -> (depths, vs)."""
    with open(path) as fh:
        rows = [ln.replace(",", " ").split() for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    try:
        float(rows[0][0])
    except (IndexError, ValueError):
        rows = rows[1:]  # header
    try:
        a = np.array([[float(v) for v in r[:2]] for r in rows], ndmin=2)
    except ValueError:
        raise ValueError("%s: two columns depth_km Vs_km/s" % path) from None
    if a.shape[1] < 2 or a[0, 0] != 0 or np.any(np.diff(a[:, 0]) <= 0) or np.any(a[:, 1] <= 0):
        raise ValueError("%s: two columns depth_km Vs_km/s, depths from 0 and increasing, Vs > 0" % path)
    return a[:, 0], a[:, 1]


def average_curve(period, velocity, min_pairs):
    """Median velocity of each period over the pairs that have one -> rows (period, velocity, pairs)."""
    rows = []
    ok = np.isfinite(velocity)
    for t in np.unique(period[ok]):
        v = velocity[ok & (period == t)]
        if v.size >= min_pairs:
            rows.append((float(t), float(np.median(v)), int(v.size)))
    return np.array(rows).reshape(-1, 3)


def depth_nodes(avg):
    """Depth nodes from 0 in steps of max(a quarter of the shortest wavelength, a quarter of the depth), to the first
    node past half the longest wavelength (the last node: the fixed half-space).

    The shortest wavelength limits the thinnest layer the data can resolve and the vertical resolution of surface
    waves decreases with depth; half the longest wavelength is the usual estimate of the investigation depth
    (Foti et al. 2018, sect. 4.2.3).  Round depths: the first step is a quarter of the shortest wavelength rounded to
    1, 2 or 5 x 10^k, the nodes below five such steps are a quarter deeper rounded to 1, 1.5, 2, 3, 4, 5, 7.5 x 10^k
    (geo.ROUND, the round numbers of the inversion frequencies; neighbours 25-50 % apart)."""
    from ..geo import ROUND, nice_number

    lam = avg[:, 0] * avg[:, 1]
    dz0, half = nice_number(float(lam.min()) / 4, "nearest", (1.0, 2.0, 5.0)), float(lam.max()) / 2
    z = [0.0]
    while z[-1] <= half + 1e-9:
        if z[-1] < 4 * dz0 - 1e-9:
            nxt = round(z[-1] + dz0, 6)
        else:
            nxt = nice_number(1.25 * z[-1], "nearest", ROUND)
        z.append(float("%.6g" % nxt))
    return np.array(z)


SMOOTH = 0.003  # RMS relative velocity misfit per unit gradient of ln Vs
DAMP = 0.015  # damping of each Gauss-Newton step in the same units as the data rows
ITERATIONS = 14
MAX_STEP = 0.15  # largest change of ln Vs per step
CONVERGED = 1e-5  # stop when no step changes ln Vs by more


def invert1d(T, d, z, log=print, group=False, vp_vs=0.0):
    """Gauss-Newton on m = ln Vs of the node model at depths z fitting the velocities d at periods T (phase
    velocities, or group velocities where group is True).

    Each step minimises |G dm - r|^2 + |S R (m + dm)|^2 + DAMP^2 |dm|^2: R is the gradient of ln Vs over the
    depth normalised by the model depth, and S = SMOOTH / (1 + (R m / s)^2)^(1/4) makes the penalty a pseudo-Huber
    one (quadratic for small gradients, linear for large ones; Charbonnier et al. 1997), so a velocity step stays
    between two nodes instead of being spread out; s, the gradient where it turns linear, is the range of ln v of
    the data.  The model itself is smoothed ("jumping", Shaw & Orcutt 1985; Constable et al. 1987), so the result
    does not drift with the number of iterations.  Start: Vs = 1.1 v at the depth v T / 3 of each average velocity v (the wavelength-depth
    approximation used for initial models, Foti et al. 2018), constant above the shallowest and below the deepest of
    these depths; a uniform start went astray on group velocities, whose kernels change sign with depth.
    The data residual and its Jacobian are divided by the observed velocities and sqrt(number of periods).
    The Jacobian is a forward difference of 1 % in Vs.  -> (vs, predicted velocities, rms in km/s per iteration)."""
    z = np.asarray(z, float)
    group = np.broadcast_to(np.asarray(group, bool), np.shape(T))
    nz = len(z)
    lam = d * T
    o = np.argsort(lam)
    vs = np.interp(z, lam[o] / 3, 1.1 * d[o])
    width = np.diff(z) / (z[-1] - z[0])
    R = np.diff(np.eye(nz), axis=0) / np.sqrt(width[:, None])  # gradient over the normalised depth
    transition = np.ptp(np.log(d))
    data_scale = 1.0 / (d * np.sqrt(len(T)))
    hist = []
    for it in range(ITERATIONS):
        g = velocity(z, vs, T, group, vp_vs)
        if np.any(g <= 0):
            raise RuntimeError("1-D forward calculation failed at the periods %s" % T[g <= 0])
        r = d - g
        G = np.zeros((len(T), nz))
        for j in range(nz):
            v2 = vs.copy()
            v2[j] *= 1.01
            g2 = velocity(z, v2, T, group, vp_vs)
            if np.any(g2 <= 0):  # a root not found: 0, which would make this column of G meaningless
                raise RuntimeError(
                    "1-D forward calculation failed at the periods %s (Vs of node %d + 1 %%)" % (T[g2 <= 0], j)
                )
            G[:, j] = (g2 - g) / 0.01
        slope = (R @ np.log(vs)) / np.sqrt(width)
        robust = SMOOTH / np.sqrt(np.hypot(1.0, slope / transition)) if transition > 0 else np.full(nz - 1, SMOOTH)
        A = np.vstack([data_scale[:, None] * G, robust[:, None] * R, DAMP * np.eye(nz)])
        b = np.concatenate([data_scale * r, -robust * (R @ np.log(vs)), np.zeros(nz)])
        dm = np.clip(np.linalg.lstsq(A, b, rcond=None)[0], -MAX_STEP, MAX_STEP)
        vs = vs * np.exp(dm)
        hist.append(float(np.sqrt(np.mean(r**2))))
        if np.abs(dm).max() < CONVERGED:
            break
    pred = velocity(z, vs, T, group, vp_vs)
    log(
        "  1-D inversion: %d iterations, relative rms misfit %.3f %%, Vs %.3f-%.3f km/s"
        % (len(hist), 100 * np.linalg.norm(data_scale * (d - pred)), vs.min(), vs.max())
    )
    return vs, pred, hist
