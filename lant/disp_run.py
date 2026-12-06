"""Step 3 (lant disp): reference curve, phase and group velocities of every pair.

Results in OUTPUT/3_disp:
  reference.csv            the reference curve used, F-J picks, and per-frequency accepted medians (16-84 %)
  dispersion.csv           the accepted values, one row per pair and frequency where c or U was accepted (the other
                           left empty when rejected): the input of `lant inv`
  .cache/                  internal cache (fj.h5, measurements.h5, copy of disp.reference_file)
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
from . import geo, reference, resources
from .signal import grid_freqs
from .step import Step, need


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


def _reusable_fj(path, stack_path, freqs, c_scan, max_dist):
    if not os.path.exists(path):
        return None
    st = os.stat(stack_path)
    want_dist = -1.0 if max_dist is None else float(max_dist)
    try:
        with h5py.File(path, "r") as h:
            same = (
                h.attrs.get("stack_size") == st.st_size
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
        max_wavelengths=None if d["max_wavelengths"] is None else float(d["max_wavelengths"]),
        reference_error=float(d["reference_error"]),
        max_jackknife_rel=None if d["max_jackknife_rel"] is None else float(d["max_jackknife_rel"]),
        slip_cycles=float(d["slip_cycles"]),
        slope_range=None if d["slope_range"] is None else [float(v) for v in d["slope_range"]],
        velocity_range=[float(v) for v in cfg["data"]["velocity_range_kms"]],
        min_points=int(d["min_points"]),
    )


def run(cfg):
    C.check_disp(cfg)
    stack = need(os.path.join(cfg["output_dir"], "2_cc", "stack.h5"), "cc")
    day_files = sorted(glob.glob(os.path.join(cfg["output_dir"], "2_cc", "days", "*.h5")))
    with Step(cfg, "3_disp", ["data", "disp", "cores"]) as step:
        n_cores, how = resources.cores(cfg["cores"])
        step.say("cores: %d (%s)" % (n_cores, how))
        nsub = sum(_n_substacks(f) for f in day_files)
        if nsub < 3 and cfg["disp"]["max_jackknife_rel"] is not None:
            raise C.ConfigError(
                "%d sub-stacks: the jackknife needs at least 3; use shorter cc.substack_hours (and run "
                "lant cc again) or set disp.max_jackknife_rel to null" % nsub
            )
        freqs = measurement_band(cfg, step)
        step.say("measurement frequencies: %d, %g-%g Hz on the 1-2-5 grid" % (len(freqs), freqs[0], freqs[-1]))
        with h5py.File(stack, "r") as h:
            cnt = h["count"][:]
            use = np.where(cnt > 0)[0]
            ccf, dist, fs = h["ccf"][use], h["dist_km"][use], float(h.attrs["fs"])
            sta1, sta2 = [x.decode() for x in h["sta1"][:]], [x.decode() for x in h["sta2"][:]]
            coords = {k: h[k][:] for k in ("lon1", "lat1", "lon2", "lat2")}
            dist_all = h["dist_km"][:]
        cache = step.path(".cache")
        os.makedirs(cache, exist_ok=True)
        for f in glob.glob(os.path.join(cache, "reference_input_*")) + glob.glob(step.path("reference_input_*")):
            os.remove(f)
        if cfg["disp"]["reference"] != "fj":  # kept with the results: lant inv rewrites its vs_model.csv
            src = cfg["disp"]["reference_file"]
            shutil.copyfile(src, os.path.join(cache, "reference_input_" + os.path.basename(src)))
        fj_path = os.path.join(cache, "fj.h5")
        legacy_fj = step.path("fj.h5")
        c_scan = reference.scan_velocities(cfg["data"]["velocity_range_kms"])
        cached_fj = _reusable_fj(fj_path, stack, freqs, c_scan, cfg["disp"]["fj_max_distance_km"])
        if cached_fj is None and os.path.exists(legacy_fj):
            cached_fj = _reusable_fj(legacy_fj, stack, freqs, c_scan, cfg["disp"]["fj_max_distance_km"])
        ref = reference.build(cfg, ccf, dist, fs, freqs, step.say, coords, n_cores, fj_image=cached_fj)
        del ccf
        reference.write_csv(step.path("reference.csv"), ref)
        st = os.stat(stack)
        md = cfg["disp"]["fj_max_distance_km"]
        with h5py.File(fj_path + ".tmp", "w") as h:
            h["freqs"], h["c"], h["image"], h["picks"] = freqs, ref["fj_c"], ref["fj_image"], ref["fj_picks"]
            h.attrs["stack_size"] = st.st_size
            h.attrs["stack_mtime"] = st.st_mtime_ns
            h.attrs["fj_max_distance_km"] = -1.0 if md is None else float(md)
        os.replace(fj_path + ".tmp", fj_path)
        defined = np.isfinite(ref["c"])
        step.say(
            "reference: %s; defined at %d of %d frequencies (%.4g-%.4g Hz)"
            % (ref["source"], defined.sum(), len(freqs), freqs[defined].min(), freqs[defined].max())
        )
        rises = reference.rising(ref["freqs"], ref["c"], ref["u"], float(np.diff(ref["fj_c"][:2])[0]))
        for band in rises if cfg["disp"]["reference"] == "fj" else []:
            step.say(
                "WARNING: the reference phase velocity rises with frequency at %.4g-%.4g Hz (its group velocity is "
                "above the phase velocity there, and the group arrival is searched around it). Real curves rarely "
                "do; where the F-J ridge is not clear it is the smoothing following scattered picks: limit "
                "disp.fj_band_hz to the clear ridge, or run lant inv on that band and give its 4_inv/start_model.csv "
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
        m = D.measure_all(
            stack, day_files, freqs, ref.get("pair_c", ref["c"]), ref.get("pair_u", ref["u"]), p, n_cores, step.say
        )
        m_path = os.path.join(cache, "measurements.h5")
        ok = D.accepted(m["reason"], m["c"])
        ok_u = D.accepted(m["reason_u"], m["u"])
        if cfg["disp"]["spatial_consistency"]:
            ok, ok_u = reject_spatial(
                m,
                ok,
                ok_u,
                freqs,
                coords,
                dist_all,
                p["slip_cycles"],
                cfg["disp"]["outlier_mad"],
                p["min_points"],
            )
        ok, ok_u = reject_outliers(m, ok, ok_u, cfg["disp"]["outlier_mad"], p["min_points"])
        if ok.any():
            cref_mat = ref.get("pair_c", ref["c"][None, :])
            rel_ref = np.abs(m["c"][ok] / np.broadcast_to(cref_mat, m["c"].shape)[ok] - 1.0)
            p90 = float(np.nanpercentile(rel_ref, 90))
            step.say("90th-percentile |c / c_ref - 1| = %.1f %%" % (100.0 * p90))
            if "pair_c" not in ref and p90 > p["reference_error"]:
                step.say(
                    "WARNING: 90th-percentile spread from 1-D reference (%.1f %%) exceeds disp.reference_error (%.1f %%): "
                    "raising disp.reference_error toward %.2f avoids ambiguous cycle anchors"
                    % (100.0 * p90, 100.0 * p["reference_error"], min(0.5, round(p90, 2)))
                )
        with h5py.File(m_path + ".tmp", "w") as h:
            for k, v in m.items():
                h[k] = v if k.startswith("reason") else v.astype(np.float32)
            h["freqs"], h["c_ref"], h["u_ref"] = freqs, ref.get("pair_c", ref["c"]), ref.get("pair_u", ref["u"])
            h["sta1"], h["sta2"], h["dist_km"] = np.array(sta1, "S"), np.array(sta2, "S"), dist_all
            h.attrs.update(
                {
                    k: ("none" if v is None else json.dumps(v) if isinstance(v, (list, tuple)) else v)
                    for k, v in p.items()
                }
            )
            h.attrs["reasons"] = str(D.REASONS)
        os.replace(m_path + ".tmp", m_path)
        change = against_previous(step.path("dispersion.csv"), ok, m["c"], freqs, sta1, sta2, dist_all)
        write_table(step.path("dispersion.csv"), ok, ok_u, m, freqs, sta1, sta2, coords, dist_all)
        med = write_medians(step.path("reference.csv"), ok, ok_u, m, freqs, ref)
        counts = D.reason_counts(m["reason"][cnt > 0])
        counts_u = D.reason_counts(m["reason_u"][cnt > 0])
        step.say("rejected phase velocities (a value can have several reasons): %s" % _reasons(counts))
        step.say("rejected group velocities: %s" % _reasons(counts_u))
        step.number("pairs measured", int(len(use)))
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
            pct = 100 * moved / max(1, both)
            step.say(
                "against the previous dispersion.csv: %d phase velocities in both, %d (%.2f %%) moved by more than half"
                " a cycle; %d new, %d no longer accepted" % (both, moved, pct, new, gone)
            )
            step.number("phase velocities moved by more than half a cycle", moved)
            step.number("phase velocities moved by more than half a cycle (%)", round(pct, 2))
        from .plotting import disp_figures

        disp_figures.make(cfg, step, ref, m, ok, ok_u, freqs, dist_all, sta1, sta2)


def reject_spatial(m, ok, ok_u, freqs, coords, dist, slip_cycles, outlier_mad, min_points):
    """Reject measurements inconsistent with overlapping nearby station-pair paths (Xu et al. 2021 sect. 5.1)."""
    from scipy.spatial import cKDTree

    lon_u = np.r_[coords["lon1"], coords["lon2"]]
    lat_u = np.r_[coords["lat1"], coords["lat2"]]
    xy_u = np.unique(np.c_[lon_u, lat_u], axis=0)
    if len(xy_u) < 4:
        return ok, ok_u
    spacing_km = float(np.median(geo.nearest_neighbour_km(xy_u[:, 0], xy_u[:, 1])))
    if spacing_km <= 0:
        return ok, ok_u
    kx, ky = geo.km_per_degree(float(np.mean(lat_u)))
    x1, y1 = coords["lon1"] * kx, coords["lat1"] * ky
    x2, y2 = coords["lon2"] * kx, coords["lat2"] * ky
    swap = (x2 < x1) | ((x2 == x1) & (y2 < y1))
    xa, ya = np.where(swap, x2, x1), np.where(swap, y2, y1)
    xb, yb = np.where(swap, x1, x2), np.where(swap, y1, y2)
    tree = cKDTree(np.c_[xa, ya, xb, yb])
    k_mad = float(outlier_mad) if outlier_mad is not None else 3.0
    R = D.REASONS

    orig_c, orig_u = ok.copy(), ok_u.copy()
    touched_c = np.zeros(len(dist), dtype=bool)
    touched_u = np.zeros(len(dist), dtype=bool)
    for q in np.where(orig_c.any(axis=1) | orig_u.any(axis=1))[0]:
        r_end = min(0.25 * float(dist[q]), 2.0 * spacing_km)
        if r_end <= 0:
            continue
        cand = tree.query_ball_point([xa[q], ya[q], xb[q], yb[q]], r_end, p=np.inf)
        if max(abs(xa[q] - xb[q]), abs(ya[q] - yb[q])) <= 2.0 * r_end:
            cand = sorted(set(cand) | set(tree.query_ball_point([xb[q], yb[q], xa[q], ya[q]], r_end, p=np.inf)))
        if len(cand) < 5:
            continue
        idx = np.asarray(cand, dtype=int)
        d11 = np.hypot(x1[idx] - x1[q], y1[idx] - y1[q])
        d22 = np.hypot(x2[idx] - x2[q], y2[idx] - y2[q])
        d12 = np.hypot(x1[idx] - x2[q], y1[idx] - y2[q])
        d21 = np.hypot(x2[idx] - x1[q], y2[idx] - y1[q])
        nb = idx[((d11 <= r_end) & (d22 <= r_end)) | ((d12 <= r_end) & (d21 <= r_end))]
        if nb.size < 5:
            continue
        for key, rkey, orig, touched, tol_floor, is_c in (
            ("c", "reason", orig_c, touched_c, 0.03, True),
            ("u", "reason_u", orig_u, touched_u, 0.05, False),
        ):
            for k in np.where(orig[q])[0]:
                vals = m[key][nb[orig[nb, k]], k]
                if vals.size < 5:
                    continue
                med = float(np.median(vals))
                mad = 1.4826 * float(np.median(np.abs(vals - med)))
                val = float(m[key][q, k])
                bad = abs(val - med) > max(k_mad * mad, tol_floor * med)
                if is_c and not bad:
                    bad = abs(dist[q] * (1.0 / val - 1.0 / med)) * freqs[k] > slip_cycles
                if bad:
                    m[rkey][q, k] |= R["spatial"]
                    touched[q] = True
    for key, rkey, touched in (("c", "reason", touched_c), ("u", "reason_u", touched_u)):
        for q in np.where(touched)[0]:
            rem = np.isfinite(m[key][q]) & (m[rkey][q] == 0)
            D._one_run(rem, m["snr"][q], min_points, m[rkey][q])
    return D.accepted(m["reason"], m["c"]), D.accepted(m["reason_u"], m["u"])


def reject_outliers(m, ok, ok_u, k_mad, min_points):
    """Per-frequency robust outlier rejection (Ma et al. 2024: > k x 1.4826 MAD from period median) for c and U."""
    if k_mad is None:
        return ok, ok_u
    R = D.REASONS
    k_mad = float(k_mad)
    for key, rkey, good in (("c", "reason", ok), ("u", "reason_u", ok_u)):
        touched = np.zeros(good.shape[0], dtype=bool)
        for j in range(good.shape[1]):
            idx = np.where(good[:, j])[0]
            if idx.size < 10:
                continue
            v = m[key][idx, j]
            med = float(np.median(v))
            mad = 1.4826 * float(np.median(np.abs(v - med)))
            if mad <= 0:
                continue
            bad = idx[np.abs(v - med) > k_mad * mad]
            if bad.size:
                m[rkey][bad, j] |= R["outlier"]
                touched[bad] = True
        for q in np.where(touched)[0]:
            rem = np.isfinite(m[key][q]) & (m[rkey][q] == 0)
            D._one_run(rem, m["snr"][q], min_points, m[rkey][q])
    return D.accepted(m["reason"], m["c"]), D.accepted(m["reason_u"], m["u"])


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
    """Write reference.csv with per-frequency medians (16-84 % for c) against the reference -> median deviation of c (%)."""
    devs = []
    with open(path, "w") as fh:
        fh.write("# reference curve: %s\n" % ref["source"])
        fh.write(
            "frequency_hz,period_s,c_ref_kms,u_ref_kms,fj_pick_kms,"
            "pairs_c,median_c_kms,p16_c_kms,p84_c_kms,deviation_c_percent,"
            "pairs_u,median_u_kms,deviation_u_percent\n"
        )
        for k, f in enumerate(freqs):
            vc = m["c"][ok[:, k], k]
            vu = m["u"][ok_u[:, k], k]
            mc = float(np.median(vc)) if vc.size else np.nan
            p16 = float(np.percentile(vc, 16)) if vc.size else np.nan
            p84 = float(np.percentile(vc, 84)) if vc.size else np.nan
            dc = 100 * (mc / ref["c"][k] - 1) if vc.size and np.isfinite(ref["c"][k]) else np.nan
            if vc.size >= 10 and np.isfinite(dc):
                devs.append(dc)
            mu = float(np.median(vu)) if vu.size else np.nan
            du = 100 * (mu / ref["u"][k] - 1) if vu.size and np.isfinite(ref["u"][k]) else np.nan
            fh.write(
                "%.6f,%.6f,%s,%s,%s,%d,%s,%s,%s,%s,%d,%s,%s\n"
                % (
                    f,
                    1.0 / f,
                    reference._v(ref["c"][k]),
                    reference._v(ref["u"][k]),
                    reference._v(ref["fj_picks"][k]),
                    vc.size,
                    reference._v(mc),
                    reference._v(p16),
                    reference._v(p84),
                    _f(dc, "%.2f"),
                    vu.size,
                    reference._v(mu),
                    _f(du, "%.2f"),
                )
            )
    return float(np.median(devs)) if devs else None
