"""Step 3 (lant disp): reference curve, phase and group velocities of every pair.

Results in OUTPUT/3_disp/data (the figures in OUTPUT/3_disp/figures):
  reference.csv            the reference curve used, its group velocity and the F-J picks
  reference_input_NAME     a copy of disp.reference_file (model or curve) as this run read it
  fj.h5                    the F-J spectrum (frequencies, velocities, max(I, 0))
  measurements.h5          every pair and frequency: phase velocity c, sigma (jackknife), reason; group velocity u,
                           u_sigma, reason_u; snr (reasons: bit masks, lant.dispersion.REASONS); side: the
                           branch measured per pair (0 symmetric component, 1 positive lags, -1 negative lags)
  dispersion.csv           the accepted values, one row per pair and frequency where c or U was accepted (the other
                           left empty when rejected): the input of `lant inv`
  median_vs_reference.csv  per frequency: accepted pairs, their median c and U, and the reference
The log compares the accepted phase velocities with those of the dispersion.csv of the previous run (if any).
"""

import csv
import glob
import json
import math
import os
import shutil

import h5py
import numpy as np

from . import config as C
from . import dispersion as D
from . import fj, reference, resources
from .signal import grid_freqs
from .step import Step, data_dir, need


def measurement_band(cfg, step):
    """disp.fmin_hz / fmax_hz, or the correlation band narrowed so that the Gaussian filters of the edge
    frequencies reach half gain inside it, f (1 -+ sqrt(ln 2 / alpha)), alpha = 5, the widest filters (short paths); the frequencies of the 1-2-5 grid inside
    (lant.signal.grid_freqs: 1.0, 1.1, ... 2.0, 2.2, ... 5.0, 5.5, ... x 10^k Hz, neighbours 4-10 % apart: about the
    constant relative spacing of AFTAN's and EGFAnalysisTimeFreq's log-spaced grids, in round numbers)."""
    d, c = cfg["disp"], cfg["cc"]
    half = math.sqrt(math.log(2) / D.ALPHA_TABLE[1][0])
    lo_raw = float(d["fmin_hz"]) if d["fmin_hz"] is not None else float(c["fmin_hz"]) / (1 - half)
    hi_raw = float(d["fmax_hz"]) if d["fmax_hz"] is not None else float(c["fmax_hz"]) / (1 + half)
    f = grid_freqs(lo_raw, hi_raw)
    if f.size < 3:
        raise C.ConfigError("measurement band %.4g-%.4g Hz holds fewer than 3 frequencies" % (lo_raw, hi_raw))
    if d["fmin_hz"] is None:
        step.derive(
            "disp.fmin_hz",
            float(f[0]),
            "lowest 1-2-5 grid frequency >= cc.fmin_hz / (1 - sqrt(ln 2 / alpha))",
        )
    if d["fmax_hz"] is None:
        step.derive(
            "disp.fmax_hz",
            float(f[-1]),
            "highest 1-2-5 grid frequency <= cc.fmax_hz / (1 + sqrt(ln 2 / alpha))",
        )
    return f


FJ_FORMAT = 2  # fj.h5 holding max(I, 0); the files of lant <= 3.2 (no fj_format) hold |I| and are not reused


def _reusable_fj(path, stack_path, freqs, c_scan, max_dist, fj_method="fj"):
    if not os.path.exists(path):
        return None
    st = os.stat(stack_path)
    want_dist = -1.0 if max_dist is None else float(max_dist)
    try:
        with h5py.File(path, "r") as h:
            same = (
                h.attrs.get("fj_format") == FJ_FORMAT
                and h.attrs.get("fj_method", "fj") == fj_method
                and h.attrs.get("stack_size") == st.st_size
                and h.attrs.get("stack_mtime") == st.st_mtime_ns
                and float(h.attrs.get("fj_max_distance_km", -2.0)) == want_dist
                and h["freqs"].shape == freqs.shape
                and np.allclose(h["freqs"][:], freqs, rtol=0, atol=1e-9)
                and h["c"].shape == c_scan.shape
                and np.allclose(h["c"][:], c_scan, rtol=0, atol=1e-9)
            )
            return h["image"][:] if same else None
    except (OSError, KeyError):
        return None


def settings(cfg):
    d = cfg["disp"]
    return dict(
        group_window=float(d["group_window"]),
        snr_min=float(d["snr_min"]),
        min_wavelengths=float(d["min_wavelengths"]),
        group_min_wavelengths=float(d["group_min_wavelengths"]),
        reference_error=float(d["reference_error"]),
        max_jackknife_rel=None if d["max_jackknife_rel"] is None else float(d["max_jackknife_rel"]),
        slip_cycles=float(d["slip_cycles"]),
        min_points=int(d["min_points"]),
        branch=d["branch"],
        alpha_mode=d["alpha_mode"],
        phase_match_isolate=bool(d["phase_match_isolate"]),
    )


def run(cfg):
    C.check_disp(cfg)
    stack = need(cfg, "2_cc", "stack.h5")
    with h5py.File(stack, "r") as h:  # the days of this stack
        day_files = [data_dir(cfg, "2_cc", "days", d) for d in h["days"][:].astype(str)]
    nsub = sum(_n_substacks(f) for f in day_files)
    if nsub < 3 and cfg["disp"]["max_jackknife_rel"] is not None:  # before the step: its last results stay
        raise C.ConfigError(
            "%d sub-stacks: the jackknife needs at least 3; use shorter cc.substack_hours (and run "
            "lant cc again) or set disp.max_jackknife_rel to null" % nsub
        )
    with Step(cfg, "3_disp", ["data", "disp", "cores"]) as step:
        n_cores, how = resources.cores(cfg["cores"])
        step.say("cores: %d (%s)" % (n_cores, how))
        freqs = measurement_band(cfg, step)
        step.say("measurement frequencies: %d, %g-%g Hz on the 1-2-5 grid" % (len(freqs), freqs[0], freqs[-1]))
        with h5py.File(stack, "r") as h:
            cnt = h["count"][:]
            use = np.where(cnt > 0)[0]
            dist = h["dist_km"][use]
            sta1, sta2 = [x.decode() for x in h["sta1"][:]], [x.decode() for x in h["sta2"][:]]
            coords = {k: h[k][:] for k in ("lon1", "lat1", "lon2", "lat2")}
            dist_all = h["dist_km"][:]
        for f in glob.glob(step.path("reference_input_*")):  # of an earlier run
            os.remove(f)
        if cfg["disp"]["reference"] != "fj":  # kept with the results: lant inv rewrites its vs_model.csv
            src = cfg["disp"]["reference_file"]
            shutil.copyfile(src, step.path("reference_input_" + os.path.basename(src)))
        fj_path = step.path("fj.h5")
        fj_method = cfg["disp"]["fj_method"]
        c_scan = reference.scan_velocities(cfg["data"]["velocity_range_kms"])
        cached_fj = _reusable_fj(fj_path, stack, freqs, c_scan, cfg["disp"]["fj_max_distance_km"], fj_method)
        X = fj.stack_spectra(stack, use, freqs, analytic=(fj_method == "mfj")) if cached_fj is None else None
        ref = reference.build(cfg, X, dist, freqs, step.say, coords, n_cores, fj_image=cached_fj)
        reference.write_csv(step.path("reference.csv"), ref)
        st = os.stat(stack)
        md = cfg["disp"]["fj_max_distance_km"]
        with h5py.File(fj_path + ".tmp", "w") as h:
            h["freqs"], h["c"], h["image"], h["picks"] = freqs, ref["fj_c"], ref["fj_image"], ref["fj_picks"]
            h.attrs["fj_format"] = FJ_FORMAT
            h.attrs["fj_method"] = fj_method
            h.attrs["stack_size"] = st.st_size
            h.attrs["stack_mtime"] = st.st_mtime_ns
            h.attrs["fj_max_distance_km"] = -1.0 if md is None else float(md)
        os.replace(fj_path + ".tmp", fj_path)
        defined = np.isfinite(ref["c"])
        step.say(
            "reference: %s; defined at %d of %d frequencies (%.4g-%.4g Hz)"
            % (ref["source"], defined.sum(), len(freqs), freqs[defined].min(), freqs[defined].max())
        )
        if cfg["data"]["array"] == "line" and cfg["disp"]["reference"] == "fj":
            spacing = station_spacing(coords)
            f_alias = reference.line_alias_frequency(freqs, ref["c"], spacing)
            if f_alias is not None:
                step.say(
                    "WARNING: stations %.3g km apart along the line: the F-J spectrum is spatially aliased above "
                    "c / (2 x spacing), from %.4g Hz at the reference (Wang et al. 2019, eq. 14); picks above it can "
                    "follow an alias: limit disp.fj_band_hz below it, or give a reference (disp.reference)"
                    % (spacing, f_alias)
                )
        rises = reference.rising(ref["freqs"], ref["c"], ref["u"], float(np.diff(ref["fj_c"][:2])[0]))
        for band in rises if cfg["disp"]["reference"] == "fj" else []:
            step.say(
                "WARNING: the reference phase velocity rises with frequency at %.4g-%.4g Hz (its group velocity is "
                "above the phase velocity there, and the group arrival is searched around it). Real curves rarely "
                "do; where the F-J ridge is not clear it is the smoothing following scattered picks: limit "
                "disp.fj_band_hz to the clear ridge, or run lant inv on that band and give its 4_inv/data/start_model.csv "
                "as the reference (disp.reference: model)." % band
            )
        if cfg["disp"]["reference"] == "fj":
            step.say(
                "CHECK figures/fj_reference.png: the reference must follow the fundamental-mode ridge (the slowest "
                "ridge at each frequency). If it does not, give one or a few points on that ridge (disp.fj_points), "
                "or limit the picks to where it does (disp.fj_band_hz), or give a model or a curve (disp.reference), "
                "and run `lant disp` again."
            )
        else:
            step.say(
                "CHECK figures/fj_reference.png: the reference (%s) and the median of the accepted pairs should "
                "follow the fundamental-mode ridge." % ref["source"]
            )
        step.say("measuring %d pairs, %d with data (%d jackknife groups: the sub-stacks)" % (len(cnt), len(use), nsub))
        p = settings(cfg)
        vel = [float(v) for v in cfg["data"]["velocity_range_kms"]][::-1]
        m = D.measure_all(
            stack, day_files, freqs, ref.get("pair_c", ref["c"]), ref.get("pair_u", ref["u"]), p, vel, n_cores, step.say
        )
        with h5py.File(step.path("measurements.h5.tmp"), "w") as h:
            for k, v in m.items():
                h[k] = v if k.startswith("reason") or k == "side" else v.astype(np.float32)
            h["freqs"], h["c_ref"], h["u_ref"] = freqs, ref.get("pair_c", ref["c"]), ref.get("pair_u", ref["u"])
            h["sta1"], h["sta2"], h["dist_km"] = np.array(sta1, "S"), np.array(sta2, "S"), dist_all
            h.attrs.update(
                {
                    k: ("none" if v is None else json.dumps(v) if isinstance(v, (list, tuple)) else v)
                    for k, v in p.items()
                }
            )
            h.attrs["reasons"] = str(D.REASONS)
        os.replace(step.path("measurements.h5.tmp"), step.path("measurements.h5"))
        ok = D.accepted(m["reason"], m["c"])
        ok_u = D.accepted(m["reason_u"], m["u"])
        change = against_previous(step.path("dispersion.csv"), ok, m["c"], freqs, sta1, sta2, dist_all)
        write_table(step.path("dispersion.csv"), ok, ok_u, m, freqs, sta1, sta2, coords, dist_all)
        med = write_medians(step.path("median_vs_reference.csv"), ok, ok_u, m, freqs, ref)
        counts = D.reason_counts(m["reason"][cnt > 0])
        counts_u = D.reason_counts(m["reason_u"][cnt > 0])
        step.say("rejected phase velocities (a value can have several reasons): %s" % _reasons(counts))
        step.say("rejected group velocities: %s" % _reasons(counts_u))
        step.number("pairs measured", int(len(use)))
        if p["branch"] == "stronger":
            n_pos, n_neg = int((m["side"][use] == 1).sum()), int((m["side"][use] == -1).sum())
            step.say("branch: stronger: positive lags for %d pairs, negative lags for %d" % (n_pos, n_neg))
            step.number("pairs measured on positive / negative lags", [n_pos, n_neg])
        step.number("pairs with a phase-velocity curve", int(ok.any(axis=1).sum()))
        step.number("accepted phase velocities", int(ok.sum()))
        step.number("pairs with a group-velocity curve", int(ok_u.any(axis=1).sum()))
        step.number("accepted group velocities", int(ok_u.sum()))
        step.number("rejections of c by reason", counts)
        step.number("rejections of U by reason", counts_u)
        if med is not None:
            step.number("median of (median c / reference - 1), %", round(med, 2))
        if change is not None:
            both, moved, new, gone = change
            step.say(
                "against the previous dispersion.csv: %d phase velocities in both, %d (%.2f %%) moved by more than half"
                " a cycle; %d new, %d no longer accepted" % (both, moved, 100 * moved / max(1, both), new, gone)
            )
            step.number("phase velocities moved by more than half a cycle since the previous run", moved)
        from .plotting import disp_figures

        disp_figures.make(cfg, step, ref, m, ok, ok_u, freqs, dist_all, sta1, sta2)


def station_spacing(coords):
    """Median distance (km) from each station of the pairs (coords lon1 lat1 lon2 lat2) to its nearest neighbour."""
    from .geo import geodesic_km

    xy = np.unique(
        np.round(np.r_[np.c_[coords["lon1"], coords["lat1"]], np.c_[coords["lon2"], coords["lat2"]]], 7), axis=0
    )
    i, j = np.triu_indices(len(xy), 1)
    d = np.atleast_1d(geodesic_km(xy[i, 0], xy[i, 1], xy[j, 0], xy[j, 1])[0])
    near = np.full(len(xy), np.inf)
    np.minimum.at(near, i, d)
    np.minimum.at(near, j, d)
    return float(np.median(near))


def against_previous(path, ok, c, freqs, sta1, sta2, dist):
    """The accepted phase velocities against those of the dispersion.csv a previous run left in path -> (in both,
    moved by more than half a cycle, new, no longer accepted), or None without one.  Half a cycle: the phase travel
    time r / c changed by more than half a period, |r / c - r / c_prev| f > 1/2; when the reference is the 3-D model
    of the previous pass, the passes are repeated until few values move."""
    if not os.path.exists(path):
        return None
    with open(path, newline="") as fh:  # station names stay text (001 is not 1)
        old = {
            (r["sta1"], r["sta2"], round(float(r["frequency_hz"]), 4)): float(r["c_kms"])
            for r in csv.DictReader(fh)
            if r["c_kms"]  # empty: a row with only an accepted group velocity
        }
    both = moved = new = 0
    for q, k in zip(*np.where(ok)):
        v = old.pop((sta1[q], sta2[q], round(float(freqs[k]), 4)), None)
        if v is None:
            new += 1
            continue
        both += 1
        moved += abs(dist[q] / c[q, k] - dist[q] / v) * freqs[k] > 0.5
    return both, int(moved), new, len(old)


def _reasons(counts):
    return ", ".join("%s %d" % (k.replace("_", " "), v) for k, v in counts.items() if v) or "none"


def _n_substacks(path):
    with h5py.File(path, "r") as h:
        return h["count"].shape[0]


def _f(x, fmt="%.5f"):
    return fmt % x if np.isfinite(x) else ""


def write_table(path, ok, ok_u, m, freqs, sta1, sta2, coords, dist):
    """One row per pair and frequency with an accepted c or U; a rejected one is left empty."""
    with open(path, "w") as fh:
        fh.write("sta1,sta2,lon1,lat1,lon2,lat2,dist_km,frequency_hz,period_s,c_kms,sigma_kms,u_kms,u_sigma_kms,snr\n")
        for q, k in zip(*np.where(ok | ok_u)):
            c, sg = (m["c"][q, k], m["sigma"][q, k]) if ok[q, k] else (np.nan, np.nan)
            u, us = (m["u"][q, k], m["u_sigma"][q, k]) if ok_u[q, k] else (np.nan, np.nan)
            fh.write(
                "%s,%s,%.6f,%.6f,%.6f,%.6f,%.4f,%.6f,%.6f,%s,%s,%s,%s,%.2f\n"
                % (
                    sta1[q],
                    sta2[q],
                    coords["lon1"][q],
                    coords["lat1"][q],
                    coords["lon2"][q],
                    coords["lat2"][q],
                    dist[q],
                    freqs[k],
                    1 / freqs[k],
                    _f(c),
                    _f(sg),
                    _f(u),
                    _f(us),
                    m["snr"][q, k],
                )
            )


def write_medians(path, ok, ok_u, m, freqs, ref):
    """Per frequency the medians of the accepted c and U against the reference; -> median of the deviations of c (%)
    over the frequencies with at least 10 pairs (an offset of the order of a branch spacing, 2 x disp.reference_error,
    points to wrong cycle counts; a steady offset of a few percent is a real difference from the reference)."""
    devs = []
    with open(path, "w") as fh:
        fh.write(
            "frequency_hz,pairs_c,median_c_kms,c_ref_kms,deviation_c_percent,pairs_u,median_u_kms,u_ref_kms,"
            "deviation_u_percent\n"
        )
        for k, f in enumerate(freqs):
            row = ["%.6f" % f]
            for key, good, r in (("c", ok, ref["c"]), ("u", ok_u, ref["u"])):
                v = m[key][good[:, k], k]
                med = float(np.median(v)) if v.size else np.nan
                dev = 100 * (med / r[k] - 1) if v.size and np.isfinite(r[k]) else np.nan
                if key == "c" and v.size >= 10 and np.isfinite(dev):
                    devs.append(dev)
                row += ["%d" % v.size, reference._v(med), reference._v(r[k]), _f(dev, "%.2f")]
            fh.write(",".join(row) + "\n")
    return float(np.median(devs)) if devs else None
