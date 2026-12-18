"""The reference phase-velocity curve of the measurement (disp.reference).

It does three things in lant.dispersion: it sets where the group arrival is looked for, it fixes the cycle count
of the phase, and the frequencies where it is defined are the frequencies measured.  It is not a term of the measured
values, but a wrong group velocity of the reference puts the search window off the arrival and changes them.  Three
sources, the common ones in the literature:
  fj     the F-J spectrum of this array (lant.fj; Wang et al. 2019), of the pairs up to disp.fj_max_distance_km
         (null: all; CC-FJpy integrates over the pairs it is given, F-J studies choose their distance range): the
         continuous ridge (independent maxima at zero smoothness) or, with guide points disp.fj_points from the
         figure, a continuous ridge constrained by all of them; smoothed with rlowess as
         GSpecDisp does (Sadeghisorkhani et al. 2018); defined over the band of the picks;
  model  a 1-D Vs node model (disp.reference_file: depth_km Vs_km/s): its fundamental Rayleigh phase velocities
         (Bensen et al. 2007 and Lin et al. 2008 use a model's prediction); defined at every frequency;
         or a 3-D model, lant inv's 4_inv/data/vs_model.csv: each pair gets its own reference, the phase slowness of the
         model averaged along the straight line between its stations (predictions of a 3-D model along the path,
         Levshin & Ritzwoller 2001), so that pairs far from the average velocity are measured as reliably as the
         others;
  file   a curve (disp.reference_file: frequency_Hz phase_velocity_km/s), e.g. picked by hand from the F-J figure:
         interpolated in ln f between its points, not extrapolated.
The F-J spectrum is always computed and drawn, so that any reference can be checked against the array's own
spectrum.  The group velocity of the reference is U = c / (1 - d ln c / d ln f) (Bensen et al. 2007 eq. 7).
"""

import os

import numpy as np

from . import fj
from .config import ConfigError
from .inversion import project as P


def group_velocity(freqs, c):
    """U = c / (1 - d ln c / d ln f), inside each run of defined values (NaN elsewhere)."""
    from .signal import runs_of

    u = np.full(len(c), np.nan)
    for k0, k1 in runs_of(np.isfinite(c)):
        if k1 - k0 >= 2:
            u[k0:k1] = c[k0:k1] / (1.0 - np.gradient(np.log(c[k0:k1]), np.log(freqs[k0:k1])))
    return u


def line_alias_frequency(freqs, c, spacing):
    """The lowest frequency where the F-J spectrum of a line of stations `spacing` km apart is spatially aliased,
    f > c / (2 spacing): pair distances are multiples of the spacing, and the transform is alias-free for k <= pi /
    spacing (Wang et al. 2019, eq. 14) -> frequency or None."""
    with np.errstate(invalid="ignore"):
        k = np.flatnonzero(freqs > c / (2.0 * spacing))
    return float(freqs[k[0]]) if k.size else None


def rising(freqs, c, u, resolved=0.0):
    """Frequency bands [(f0, f1)] where c rises with frequency (anomalous dispersion): the reference has U > c, or
    U <= 0 where it rises steeply (d ln c / d ln f >= 1), by more than `resolved` (km/s; for an F-J reference the velocity step of the image: a smaller rise
    is below what the picks resolve)."""
    from .signal import runs_of

    up = np.isfinite(c) & ((u > c) | (u <= 0))
    out = []
    for k0, k1 in runs_of(up):
        start = max(k0 - 1, 0)  # c before the rise
        if np.nanmax(c[start : min(k1 + 1, len(c))]) - c[start] > resolved * (1 + 1e-6):
            out.append((float(freqs[k0]), float(freqs[k1 - 1])))
    return out


def from_model(path, freqs, vp_vs=0.0):
    from .inversion.start_model import phase_velocity, read_node_model

    z, vs = read_node_model(path)
    c = np.full(len(freqs), np.nan)
    for i0 in range(0, len(freqs), 60):  # surfdisp96 takes at most 80 periods at a time
        c[i0 : i0 + 60] = phase_velocity(z, vs, 1.0 / freqs[i0 : i0 + 60], vp_vs=vp_vs)
    c[c <= 0] = np.nan
    return c


def from_file(path, freqs):
    a = np.loadtxt(path, ndmin=2, comments="#")
    if a.shape[1] < 2 or len(a) < 2:
        raise ValueError("%s: two columns frequency_Hz phase_velocity_km/s, at least two rows" % path)
    a = a[np.argsort(a[:, 0])]
    if np.any(np.diff(a[:, 0]) <= 0) or np.any(a[:, :2] <= 0):
        raise ValueError("%s: frequencies must be distinct and positive, velocities positive" % path)
    c = np.exp(np.interp(np.log(freqs), np.log(a[:, 0]), np.log(a[:, 1])))
    c[(freqs < a[0, 0] * (1 - 1e-9)) | (freqs > a[-1, 0] * (1 + 1e-9))] = np.nan
    return c


def scan_velocities(vrange):
    """F-J velocity axis: half the slowest to 1.5 x the fastest of data.velocity_range_kms, 400 steps or finer."""
    lo, hi = 0.5 * float(vrange[0]), 1.5 * float(vrange[1])
    dc = float("%.1g" % ((hi - lo) / 400))
    return np.arange(lo, hi + dc / 2, dc)


def is_3d(path):
    """True for lant inv's vs_model.csv (header lon,lat,depth_km,vs_kms,...)."""
    with open(path) as fh:
        head = fh.readline().replace(" ", "").lower()
    return head.startswith("lon,lat,depth")


def _column_phase(args):
    from .inversion.start_model import phase_velocity

    z, vs, freqs, vp_vs = args
    c = np.concatenate([phase_velocity(z, vs, 1.0 / freqs[i : i + 60], vp_vs=vp_vs) for i in range(0, len(freqs), 60)])
    c[c <= 0] = np.nan
    return c


def pair_curves(path, coords, freqs, n_cores=1, log=print, vp_vs=0.0):
    """Each pair's reference from a 3-D model (lant inv's vs_model.csv): phase velocity maps of the columns
    (surfdisp96), the slowness averaged along the straight line between the stations -> (c, u) [npair, nf]."""
    log(
        "NOTE: a 3-D model as the reference: use it for one more lant disp at most; repeating lant inv and lant disp "
        "with each new model pulls the measurements towards the model (methods, section 4)"
    )
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    lon, lat, dep = (np.unique(a[:, k]) for k in range(3))
    o = np.lexsort((a[:, 2], a[:, 1], a[:, 0]))
    V = a[o, 3].reshape(len(lon), len(lat), len(dep))
    cols, inv = np.unique(V.reshape(-1, len(dep)).astype(np.float32), axis=0, return_inverse=True)
    jobs = [(dep, col, freqs, vp_vs) for col in cols]
    log("3-D reference: phase velocities of %d distinct model columns (%d nodes)" % (len(cols), len(lon) * len(lat)))
    if n_cores > 1:
        from .resources import limit_threads, processes

        # one BLAS / OpenMP thread per worker (the workers share the cores), no more workers than columns
        with processes(min(n_cores, len(jobs)), initializer=limit_threads, initargs=(1,)) as ex:
            c = np.array(list(ex.map(_column_phase, jobs, chunksize=16)))
    else:
        c = np.array([_column_phase(j) for j in jobs])
    S = (1.0 / c)[np.asarray(inv).ravel()].reshape(len(lon), len(lat), len(freqs))
    lo1, la1, lo2, la2 = (np.asarray(coords[k], float) for k in ("lon1", "lat1", "lon2", "lat2"))
    log("3-D reference: slowness along the paths of %d pairs" % len(lo1))
    step = 0.5 * min(lon[1] - lon[0], lat[1] - lat[0])
    cp = np.full((len(lo1), len(freqs)), np.nan)
    for q in range(len(lo1)):
        m = int(np.hypot(lo2[q] - lo1[q], la2[q] - la1[q]) / step) + 2
        s = (np.arange(m) + 0.5) / m
        x = np.interp(lo1[q] + s * (lo2[q] - lo1[q]), lon, np.arange(len(lon)))
        y = np.interp(la1[q] + s * (la2[q] - la1[q]), lat, np.arange(len(lat)))
        i, j = np.minimum(x.astype(int), len(lon) - 2), np.minimum(y.astype(int), len(lat) - 2)
        fx, fy = (x - i)[:, None], (y - j)[:, None]
        sl = (
            (1 - fx) * (1 - fy) * S[i, j]
            + fx * (1 - fy) * S[i + 1, j]
            + (1 - fx) * fy * S[i, j + 1]
            + fx * fy * S[i + 1, j + 1]
        )
        cp[q] = 1.0 / sl.mean(axis=0)
    return cp, np.array([group_velocity(freqs, row) for row in cp])


def fj_picks(img, c_scan, freqs, points, band, vrange, smoothness=0.0):
    """Guide points take precedence. Search only the expected speed range."""
    inside = (c_scan >= float(vrange[0])) & (c_scan <= float(vrange[1]))
    img, c_scan = img[:, inside], c_scan[inside]
    if points:
        picks = fj.trace(img, c_scan, freqs, points, band)
    elif smoothness:
        picks = fj.ridge(img, c_scan, freqs, band, smoothness)
    else:
        picks = fj.pick(img, c_scan, freqs, band)
    picks[(picks < float(vrange[0])) | (picks > float(vrange[1]))] = np.nan
    return picks


def build(cfg, X, dist, freqs, log=print, coords=None, n_cores=1, fj_image=None):
    """-> dict(freqs, c, u, fj_image, fj_c, fj_picks, source); with a 3-D model also pair_c, pair_u [pairs of the
    stack, nf] (c, u: their medians over the pairs).  X: the spectra of the pairs with data (fj.stack_spectra), at
    distances dist; not needed with fj_image (the image of fj.h5)."""
    d = cfg["disp"]
    c_scan = scan_velocities(cfg["data"]["velocity_range_kms"])
    if fj_image is not None:
        img = fj_image
        log("F-J spectrum: reused from fj.h5")
    else:
        near = dist <= (np.inf if d["fj_max_distance_km"] is None else float(d["fj_max_distance_km"]))
        n = len(np.unique(np.round(dist[near], 6)))  # the distances of the F-J integral (fj.fj_integral)
        if n < 2:
            raise ConfigError(
                "the F-J spectrum needs pairs at two distances at least: %d pair%s at %d distance%s within "
                "disp.fj_max_distance_km = %s (the shortest pair is %.3g km)"
                % (near.sum(), "" if near.sum() == 1 else "s", n, "" if n == 1 else "s", d["fj_max_distance_km"],
                   dist.min())
            )  # fmt: skip
        fj_label = "Modified F-J spectrum" if np.iscomplexobj(X) else "F-J spectrum"
        log(
            "%s: %d pairs (up to %g km: disp.fj_max_distance_km), %d frequencies, velocities %.3g-%.3g km/s"
            % (fj_label, near.sum(), dist[near].max(), len(freqs), c_scan[0], c_scan[-1])
        )
        img = fj.image(X[near], dist[near], freqs, c_scan, log)
    band = d["fj_band_hz"]
    points = d["fj_points"]
    smoothness = d["fj_smoothness"]
    picks = fj_picks(img, c_scan, freqs, points, band, cfg["data"]["velocity_range_kms"], smoothness)
    vp_vs = P.vp_vs(cfg)  # the model's Vp as lant inv takes it
    material = " (Vp/Vs %g)" % vp_vs if vp_vs else ""
    if d["reference"] == "fj":
        c = fj.smooth_curve(freqs, picks)
        if points:
            how = "F-J ridge through %d guide %s" % (len(points), "point" if len(points) == 1 else "points")
        elif smoothness:
            how = "F-J continuous ridge (smoothness %g)" % smoothness
        else:
            how = "F-J maxima"
        source = how + (" in %g-%g Hz" % tuple(band) if band else "")
    elif d["reference"] == "model" and is_3d(d["reference_file"]):
        pair_c, pair_u = pair_curves(d["reference_file"], coords, freqs, n_cores, log, vp_vs)
        with np.errstate(all="ignore"):
            c = np.nanmedian(pair_c, axis=0)
        source = "3-D model %s, along each pair's path%s" % (os.path.basename(d["reference_file"]), material)
    elif d["reference"] == "model":
        c = from_model(d["reference_file"], freqs, vp_vs)
        source = "1-D model %s%s" % (os.path.basename(d["reference_file"]), material)
    else:
        c = from_file(d["reference_file"], freqs)
        source = "curve %s" % os.path.basename(d["reference_file"])
    if np.isfinite(c).sum() < 2:
        raise RuntimeError("the reference curve (%s) covers fewer than 2 measurement frequencies" % source)
    out = dict(
        freqs=freqs,
        c=c,
        u=group_velocity(freqs, c),
        fj_image=img,
        fj_c=c_scan,
        fj_picks=picks,
        fj_ridge=bool(points or smoothness),
        fj_points=points if d["reference"] == "fj" else None,
        source=source,
    )
    if d["reference"] == "model" and is_3d(d["reference_file"]):
        out.update(pair_c=pair_c, pair_u=pair_u)
    return out


def write_csv(path, ref):
    with open(path, "w") as fh:
        fh.write("# reference curve: %s\nfrequency_hz,period_s,c_ref_kms,u_ref_kms,fj_pick_kms\n" % ref["source"])
        for f, c, u, p in zip(ref["freqs"], ref["c"], ref["u"], ref["fj_picks"]):
            fh.write("%.6f,%.6f,%s,%s,%s\n" % (f, 1 / f, _v(c), _v(u), _v(p)))


def _v(x):
    return "" if not np.isfinite(x) else "%.5f" % x
