"""Two-station Rayleigh phase and group velocities of every pair (lant disp, with lant.reference).

For each pair of the stack, at the measurement frequencies f (the 1-2-5 grid of lant.signal.grid_freqs in the band):
  1. symmetric component: the average of the positive and the time-reversed negative lags (Bensen et al. 2007);
  2. narrow-band analytic signals, Gaussian filters exp(-alpha ((f' - f) / f)^2) (FTAN; Levshin & Ritzwoller 2001),
     alpha from the pair distance as in EGFAnalysisTimeFreq (alpha_of);
  3. group arrival t_g: the envelope maximum between dist / ((1 + w) U_ref) and dist / ((1 - w) U_ref), w =
     disp.group_window, U_ref the reference group velocity; a maximum on the edge of this window is no arrival;
     signal-to-noise ratio: the envelope at t_g over the rms of the filtered signal in the trailing background
     window (from max(two periods after the signal window, half the lag window) to the end, at least the last 15 %;
     Bensen et al. 2007);
     group velocity: t_g belongs to the instantaneous frequency of the filtered signal at the arrival, not to the
     centre of the filter (Levshin et al. 1972; Bensen et al. 2007); within each run of consecutive arrivals the
     group times are interpolated (in ln f) from the instantaneous frequencies back onto the measurement
     frequencies, U = dist / t_g;
  4. phase by the phase-matched filter (Herrin & Goforth 1977; FTAN): the spectrum is multiplied by exp(i Psi),
     Psi(w) = integral of t_g dw, which takes the dispersion out of the arrival, and the Gaussian-weighted sum
     around f gives its phase Phi(f); the phase travel time t_p = -(Phi - pi/4) / (2 pi f) + N / f, where pi/4 is
     the far-field phase of the 2-D Green's function in the correlation (Lin et al. 2008) and N the cycle count;
     t_g here and in step 5 is the group-time curve of step 3, at the instantaneous frequencies, as AFTAN builds
     the filter from the measured group-velocity curve (the envelope maxima at the filter centres are off by up to
     a period where the dispersion is steep, and turn the phase by up to half a cycle there);
  5. cycle count: at the lowest frequency of each run of usable frequencies, the N that brings dist / t_p closest to
     the reference; this is unambiguous when the reference is within half a branch spacing, i.e. when the path is
     at most 1 / (2 e) wavelengths long for a reference error e (disp.reference_error); then N is followed to the
     next frequency with the measured group delay, w_k t_k = w_(k-1) t_(k-1) + (t_g,k + t_g,k-1) / 2 (w_k - w_(k-1))
     (AFTAN), on a grid four times finer than the measurement grid; a jump of more than disp.slip_cycles of a cycle
     ends the run;
  6. error: delete-one-group jackknife over the sub-stacks of the cc step (each sub-stack left out in turn; Efron &
     Stein 1981), sigma^2 = (g - 1) / g sum (c_i - mean)^2, for c and for U; it measures the repeatability over
     time only;
  7. quality control (every threshold in disp), for c and U separately: SNR >= snr_min; path >= min_wavelengths
     wavelengths (Bensen et al. 2007; Luo et al. 2015); sigma <= max_jackknife_rel x the velocity; then of the
     accepted frequencies the longest consecutive run, at least min_points long, is the pair's curve (one segment
     per pair, as the manual of EGFAnalysisTimeFreq advises).  The cycle count and the phase tracking concern c
     only; U needs no cycle count.
Every rejected value keeps its reasons (REASONS, a bit mask): reason for c, reason_u for U.
"""

import json

import numpy as np

from .signal import analytic_bank, branches, runs_of

# Width of the Gaussian filters against pair distance, EGFAnalysisTimeFreq.m line 1090 (Yao et al. 2006): distance
# (km) and alpha, linear in between; 5 for the paths of a dense array, narrower filters on longer paths, where the
# dispersed wave train is longer
ALPHA_TABLE = (
    (0.0, 100.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 20000.0),
    (5.0, 8.0, 12.0, 20.0, 25.0, 35.0, 50.0, 75.0),
)


def alpha_of(dist):
    """alpha of the Gaussian filters of a pair dist km apart (ALPHA_TABLE)."""
    return np.interp(dist, *ALPHA_TABLE)


PHI0 = np.pi / 4
FINE = 4  # phase tracked on a grid FINE times denser than the measurement grid

REASONS = {
    "no_data": 1,
    "no_reference": 2,
    "path_short": 4,
    "path_long": 1024,
    "no_arrival": 8,
    "snr": 16,
    "cycle_ambiguous": 32,
    "phase_slip": 64,
    "jackknife": 128,
    "out_of_range": 2048,
    "slope": 4096,
    "outlier": 8192,
    "spatial": 16384,
    "short_run": 256,
    "not_longest_run": 512,
}


def matched_phase(sig, fs, ffine, tg_fine, alpha, phi0=PHI0, taper_s=1.0):
    """Phase travel times (cycle count 0) at ffine of the one-sided signals sig [n, nt] (t = 0 first), with the
    phase-matched filter of the group delays tg_fine -> [n, nf]."""
    sig = np.atleast_2d(sig)
    nt = sig.shape[-1]
    w = np.ones(nt)
    ntap = max(1, min(nt // 2, int(taper_s * fs)))
    w[-ntap:] = 0.5 + 0.5 * np.cos(np.pi * np.arange(ntap) / ntap)
    nfft = int(2 ** np.ceil(np.log2(max(4 * nt, 4096))))
    X = np.fft.rfft(sig * w, n=nfft, axis=-1)
    f = np.fft.rfftfreq(nfft, 1 / fs)
    tg = np.interp(f, ffine, tg_fine)
    psi = 2 * np.pi * np.concatenate([[0.0], np.cumsum(0.5 * (tg[1:] + tg[:-1]) * np.diff(f))])
    psi_c = np.interp(ffine, f, psi)
    tp = np.full((len(sig), len(ffine)), np.nan)
    half = np.sqrt(20.0 / alpha)  # the Gaussian is below 2e-9 beyond
    df = f[1]
    for k, fc in enumerate(ffine):
        i0, i1 = max(1, int(fc * (1 - half) / df)), min(len(f), int(fc * (1 + half) / df) + 2)
        g = np.exp(-alpha * ((f[i0:i1] - fc) / fc) ** 2)
        z = np.sum(X[:, i0:i1] * g * np.exp(1j * (psi[i0:i1] - psi_c[k])), axis=-1)
        ok = z != 0
        tp[ok, k] = -(np.angle(z[ok]) - phi0) / (2 * np.pi * fc)
    return tp


def group_arrival(env, fs, dist, u_ref, window):
    """Envelope maximum inside the group window -> (t_g, index) or (nan, -1) when the maximum is on its edge."""
    t0, t1 = dist / ((1 + window) * u_ref), dist / ((1 - window) * u_ref)
    i0, i1 = int(np.floor(t0 * fs)), min(env.size - 1, int(np.ceil(t1 * fs)))
    if i1 - i0 < 2:
        return np.nan, -1
    j = i0 + int(np.argmax(env[i0 : i1 + 1]))
    if j <= i0 or j >= i1:
        return np.nan, -1
    y0, y1, y2 = env[j - 1], env[j], env[j + 1]
    den = y0 - 2 * y1 + y2
    frac = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    return (j + frac) / fs, j


def instantaneous_frequency(an, j, fs):
    """Instantaneous frequency (Hz) of a narrow-band analytic signal at sample j: central difference of its phase,
    the mean of the two one-sample steps, each unwrapped to (-pi, pi] (unambiguous up to fs / 2; AFTAN's fmax unwraps
    the steps in the same way; one difference over two samples would wrap above fs / 4)."""
    return float(np.angle(an[j + 1] * np.conj(an[j])) + np.angle(an[j] * np.conj(an[j - 1]))) * fs / (4 * np.pi)


def group_times(freqs, f_inst, tg):
    """Group times measured at the instantaneous frequencies f_inst, interpolated in ln f onto freqs within each run
    of consecutive arrivals (never across a gap, never beyond the run) -> [nf], NaN where not covered."""
    out = np.full(len(freqs), np.nan)
    ok = np.isfinite(tg) & np.isfinite(f_inst) & (f_inst > 0)
    for k0, k1 in runs_of(ok):
        if k1 - k0 < 2:
            continue
        fi, t = f_inst[k0:k1], tg[k0:k1]
        o = np.argsort(fi)
        fi, t = fi[o], t[o]
        inside = (freqs >= fi[0]) & (freqs <= fi[-1])
        out[inside] = np.interp(np.log(freqs[inside]), np.log(fi), t)
    return out


def group_arrivals_dp(env, an, fs, dist, freqs, u_ref, window, ks):
    """Continuous DP group-velocity ridge tracking over interior envelope peaks -> (tg, f_inst, peak_idx)."""
    nf, nt = env.shape
    tg = np.full(nf, np.nan)
    fi = np.full(nf, np.nan)
    jj = np.full(nf, -1, int)
    cands = {}
    for k in ks:
        t0, t1 = dist / ((1 + window) * u_ref[k]), dist / ((1 - window) * u_ref[k])
        i0, i1 = max(1, int(np.floor(t0 * fs))), min(nt - 2, int(np.ceil(t1 * fs)))
        if i1 - i0 < 2:
            continue
        seg = env[k, i0 : i1 + 1]
        vmax = float(seg.max())
        if vmax <= 0:
            continue
        rel_pks = np.where((seg[1:-1] >= seg[:-2]) & (seg[1:-1] > seg[2:]))[0] + 1
        if not rel_pks.size:
            continue
        pks = rel_pks + i0
        pks = pks[env[k, pks] >= 0.25 * vmax]
        if pks.size > 6:
            pks = pks[np.argsort(env[k, pks])[-6:]]
        lst = []
        for j in pks:
            y0, y1, y2 = env[k, j - 1], env[k, j], env[k, j + 1]
            den = y0 - 2 * y1 + y2
            frac = 0.5 * (y0 - y2) / den if den < 0 else 0.0
            tp = (j + frac) / fs
            lst.append((tp, int(j), dist / tp, float(np.log(max(y1 / vmax, 1e-6)))))
        if lst:
            cands[int(k)] = lst
    has = np.array([k in cands for k in range(nf)])
    for r0, r1 in runs_of(has):
        dp, back = [], []
        for k in range(r0, r1):
            cl = cands[k]
            node = np.array([lh - 0.5 * (np.log(u / u_ref[k]) / window) ** 2 for _, _, u, lh in cl])
            if k == r0:
                dp.append(node)
                back.append(np.full(len(cl), -1, int))
            else:
                prev_cl, prev_dp = cands[k - 1], dp[-1]
                sig_step = max(0.05, 1.5 * abs(float(np.log(freqs[k] / freqs[k - 1]))))
                dref = float(np.log(u_ref[k] / u_ref[k - 1]))
                cur = np.full(len(cl), -np.inf)
                bp = np.full(len(cl), -1, int)
                for m, (_, _, u, _) in enumerate(cl):
                    du = np.array([np.log(u / pu) - dref for _, _, pu, _ in prev_cl])
                    scores = prev_dp - 0.5 * (du / sig_step) ** 2
                    best_p = int(np.argmax(scores))
                    cur[m] = node[m] + scores[best_p]
                    bp[m] = best_p
                dp.append(cur)
                back.append(bp)
        m = int(np.argmax(dp[-1]))
        for idx_r in range(r1 - r0 - 1, -1, -1):
            k = r0 + idx_r
            tp, j, _, _ = cands[k][m]
            tg[k], jj[k] = tp, j
            fi[k] = instantaneous_frequency(an[k], j, fs)
            m = back[idx_r][m]
    return tg, fi, jj


def _arrivals(an, fs, dist, freqs, u_ref, window, ks):
    """Group times and instantaneous frequencies at the filter indices ks of one analytic bank [nf, nt]."""
    tg, fi, _ = group_arrivals_dp(np.abs(an), an, fs, dist, freqs, u_ref, window, ks)
    return tg, fi


def _check_slope(c, freqs, slope_range, reason):
    """Mark adjacent steps outside slope_range [min, max] of d ln c / d ln f (Xu et al. 2021)."""
    slo, shi = float(slope_range[0]), float(slope_range[1])
    ok = np.isfinite(c) & (reason == 0)
    for k0, k1 in runs_of(ok):
        if k1 - k0 < 2:
            continue
        s = np.diff(np.log(c[k0:k1])) / np.diff(np.log(freqs[k0:k1]))
        bad = (s < slo) | (s > shi)
        if not bad.any():
            continue
        for i in np.where(bad)[0]:
            if i == 0 and (len(s) == 1 or not bad[1]):
                reason[k0] |= REASONS["slope"]
            else:
                reason[k0 + i + 1] |= REASONS["slope"]


def _one_run(ok, snr, min_points, reason):
    """Keep the longest run of ok (at least min_points); mark the others in reason."""
    R = REASONS
    runs = [(k0, k1) for k0, k1 in runs_of(ok) if k1 - k0 >= min_points]
    for k0, k1 in runs_of(ok):
        if k1 - k0 < min_points:
            reason[k0:k1] |= R["short_run"]
    if len(runs) > 1:  # the longest; of equally long ones the higher mean SNR (frequencies without an SNR: 0)
        best = max(runs, key=lambda r: (r[1] - r[0], np.nan_to_num(snr[r[0] : r[1]]).mean()))
        for k0, k1 in runs:
            if (k0, k1) != best:
                reason[k0:k1] |= R["not_longest_run"]


def track(tp0, ffine, tg, dist, c_ref, slip):
    """Cycle count at ffine[0] from the reference, then followed upwards -> phase travel times (NaN after a slip)."""
    T = 1.0 / ffine
    om = 2 * np.pi * ffine
    tp = np.full(len(ffine), np.nan)
    tp[0] = tp0[0] + np.round((dist / c_ref - tp0[0]) / T[0]) * T[0]
    for k in range(1, len(ffine)):
        pred = (om[k - 1] * tp[k - 1] + 0.5 * (tg[k] + tg[k - 1]) * (om[k] - om[k - 1])) / om[k]
        cand = tp0[k] + np.round((pred - tp0[k]) / T[k]) * T[k]
        if abs(cand - pred) > slip * T[k]:
            break
        tp[k] = cand
    return tp


def measure_pair(sym, subsets, dist, fs, freqs, c_ref, u_ref, p):
    """One pair.  sym: one-sided symmetric component of the stack; subsets: those of the delete-one-group stacks
    [g, nt]; p: the disp settings.  -> dict of arrays over freqs: c, sigma, reason (phase), u, u_sigma, reason_u
    (group), snr."""
    nf = len(freqs)
    out = empty_result(nf)
    R = REASONS
    have_ref = np.isfinite(c_ref) & np.isfinite(u_ref)
    out["reason"][~have_ref] |= R["no_reference"]
    short = dist < p["min_wavelengths"] * c_ref / freqs
    out["reason"][have_ref & short] |= R["path_short"]
    if p.get("max_wavelengths") is not None:
        long_ = dist > p["max_wavelengths"] * c_ref / freqs
        out["reason"][have_ref & long_] |= R["path_long"]
    alpha = alpha_of(dist)
    an = analytic_bank(sym[None, :], fs, freqs, alpha)[0]
    env = np.abs(an)
    nt = sym.size
    t = np.arange(nt) / fs
    ks = np.where(have_ref & ~short & ((out["reason"] & R["path_long"]) == 0))[0]
    tg, f_inst, jj = group_arrivals_dp(env, an, fs, dist, freqs, u_ref, p["group_window"], ks)
    for k in ks:
        j = int(jj[k])
        if j < 0:
            out["reason"][k] |= R["no_arrival"]
            continue
        t_end = dist / ((1 - p["group_window"]) * u_ref[k]) + 2.0 / freqs[k]
        t_n0 = min(max(t_end, 0.5 * t[-1]), 0.85 * t[-1])
        m = t > t_n0
        if not m.any():
            m = t > 0.85 * t[-1]
        noise = np.sqrt(np.mean(np.real(an[k, m]) ** 2)) + 1e-30
        out["snr"][k] = env[k, j] / noise
        if out["snr"][k] < p["snr_min"]:
            out["reason"][k] |= R["snr"]
    usable = out["reason"] == 0
    tgu = _group(out, sym, subsets, dist, fs, freqs, c_ref, u_ref, p, tg, f_inst, usable)
    for k0, k1 in runs_of(usable):
        if k1 - k0 < p["min_points"]:
            out["reason"][k0:k1] |= R["short_run"]
            continue
        if dist * freqs[k0] / c_ref[k0] > 1.0 / (2.0 * p["reference_error"]):
            out["reason"][k0:k1] |= R["cycle_ambiguous"]
            continue
        n = k1 - k0  # FINE - 1 frequencies, evenly in ln f, between neighbouring measurement frequencies
        ffine = np.exp(np.interp(np.arange((n - 1) * FINE + 1) / FINE, np.arange(n), np.log(freqs[k0:k1])))
        g = np.isfinite(tgu[k0:k1])  # the group times of step 3; at the run's ends nearest-value extension
        tg_run = tgu[k0:k1] if g.sum() >= 2 else tg[k0:k1]
        g = np.isfinite(tg_run)
        tgf = np.interp(np.log(ffine), np.log(freqs[k0:k1][g]), tg_run[g])
        tp0 = matched_phase(np.vstack([sym[None, :], subsets]) if len(subsets) else sym[None, :], fs, ffine, tgf, alpha)
        tp = track(tp0[0], ffine, tgf, dist, c_ref[k0], p["slip_cycles"])
        at = np.arange(k1 - k0) * FINE  # the measurement frequencies on the fine grid
        c = dist / tp[at]
        out["reason"][k0:k1][~np.isfinite(c)] |= R["phase_slip"]
        out["c"][k0:k1] = c
        if len(subsets) >= 3:
            T = 1.0 / ffine[at]
            tj = tp0[1:, at]
            tj = tj + np.round((tp[at][None, :] - tj) / T) * T  # each delete-one-group value on the stack's cycle
            cj = dist / tj
            g = cj.shape[0]
            out["sigma"][k0:k1] = np.sqrt((g - 1) / g * np.sum((cj - cj.mean(0)) ** 2, axis=0))
    ok = np.isfinite(out["c"]) & (out["reason"] == 0)
    with np.errstate(invalid="ignore"):
        lam_short = ok & (dist < p["min_wavelengths"] * out["c"] / freqs)
        out["reason"][lam_short] |= R["path_short"]
        if p.get("max_wavelengths") is not None:
            lam_long = ok & (dist > p["max_wavelengths"] * out["c"] / freqs)
            out["reason"][lam_long] |= R["path_long"]
        if p.get("velocity_range") is not None:
            vmin, vmax = (float(v) for v in p["velocity_range"])
            out["reason"][ok & ((out["c"] < vmin) | (out["c"] > vmax))] |= R["out_of_range"]
        if p["max_jackknife_rel"] is not None:
            bad = ok & ~(out["sigma"] <= p["max_jackknife_rel"] * out["c"])
            out["reason"][bad] |= R["jackknife"]
    if p.get("slope_range") is not None:
        _check_slope(out["c"], freqs, p["slope_range"], out["reason"])
    ok = np.isfinite(out["c"]) & (out["reason"] == 0)
    _one_run(ok, out["snr"], p["min_points"], out["reason"])
    return out


def empty_result(nf, reason=0):
    return dict(
        c=np.full(nf, np.nan),
        sigma=np.full(nf, np.nan),
        reason=np.full(nf, reason, np.int32),
        u=np.full(nf, np.nan),
        u_sigma=np.full(nf, np.nan),
        reason_u=np.full(nf, reason, np.int32),
        snr=np.full(nf, np.nan),
    )


def _group(out, sym, subsets, dist, fs, freqs, c_ref, u_ref, p, tg, f_inst, usable):
    """Group velocity U and its quality control (step 3 and 7 for U), into out["u"], out["u_sigma"],
    out["reason_u"] -> the group times at freqs (from the instantaneous frequencies; NaN where not covered)."""
    R = REASONS
    reason = out["reason"].copy()  # the reasons common to c and U so far
    tgc = np.where(usable, tg, np.nan)
    tgu = group_times(freqs, np.where(usable, f_inst, np.nan), tgc)
    covered = np.isfinite(tgu)
    reason[covered] &= R["no_reference"] | R["path_short"] | R["path_long"]  # inside a run of good arrivals
    reason[~covered & (reason == 0)] |= R["no_arrival"]
    g_min = float(p.get("group_min_wavelengths", p["min_wavelengths"]))
    have_ref = np.isfinite(c_ref)
    reason[have_ref & (dist < g_min * c_ref / freqs)] |= R["path_short"]
    with np.errstate(divide="ignore", invalid="ignore"):
        u = dist / tgu
    out["u"] = u
    if len(subsets) >= 3 and covered.any():
        ks = np.where(usable)[0]
        an = analytic_bank(np.asarray(subsets), fs, freqs, alpha_of(dist))
        uj = np.empty((len(subsets), len(freqs)))
        for g in range(len(subsets)):
            tj, fj_, _ = group_arrivals_dp(np.abs(an[g]), an[g], fs, dist, freqs, u_ref, p["group_window"], ks)
            with np.errstate(divide="ignore", invalid="ignore"):
                uj[g] = dist / group_times(freqs, fj_, tj)
        g = len(subsets)
        with np.errstate(invalid="ignore"):
            out["u_sigma"] = np.sqrt((g - 1) / g * np.sum((uj - uj.mean(0)) ** 2, axis=0))
    if p["max_jackknife_rel"] is not None:
        with np.errstate(invalid="ignore"):
            bad = covered & (reason == 0) & ~(out["u_sigma"] <= p["max_jackknife_rel"] * u)
        reason[bad] |= R["jackknife"]
    _one_run(covered & (reason == 0), out["snr"], p["min_points"], reason)
    out["reason_u"] = reason
    return tgu


def accepted(reason, c):
    return (reason == 0) & np.isfinite(c)


def reason_counts(reason):
    return {k: int(((reason & v) > 0).sum()) for k, v in REASONS.items()}


# ------------------------------------------------------------------------------------------------- all pairs
G = {}


def _init(shared):
    import h5py

    from . import resources

    G.update(shared)
    resources.limit_threads(1)
    # the stack and the day files stay open in the worker, their pair indices read once (not again for every task)
    G["stack_file"] = h5py.File(G["stack"], "r")
    raw_n = G["stack_file"].attrs.get("notches_hz", "[]")
    G["notches"] = json.loads(raw_n.decode() if isinstance(raw_n, bytes) else raw_n)
    G["days"] = [h5py.File(f, "r") for f in G["day_files"]]
    G["day_pairs"] = [h["pair"][:] for h in G["days"]]


def _chunk(idx):
    """Measure the pairs idx (increasing indices of the stack)."""
    from .correlate import apply_notches

    fs, maxlag = G["fs"], G["maxlag"]
    h = G["stack_file"]
    x = h["ccf"][idx].astype(np.float64)
    dist = h["dist_km"][idx]
    cnt = h["count"][idx]
    subs, wts = _substacks(idx)
    if G["notches"] and subs.size:
        subs = apply_notches(subs, fs, G["notches"])
    total = x * cnt[:, None]
    res = []
    for q in range(len(idx)):
        if cnt[q] == 0:
            res.append(empty_result(len(G["freqs"]), REASONS["no_data"]))
            continue
        pos, neg = branches(x[q : q + 1], fs, maxlag)
        sym = 0.5 * (pos + neg)[0]
        sets = delete_one_stacks(total[q], cnt[q], subs[:, q], wts[:, q], fs, maxlag, sym.size)
        cr, ur = (r[idx[q]] if r.ndim == 2 else r for r in (G["c_ref"], G["u_ref"]))  # one per pair: 3-D model
        res.append(measure_pair(sym, sets, dist[q], fs, G["freqs"], cr, ur, G["p"]))
    return idx, res


def delete_one_stacks(total, count, subs, wts, fs, maxlag, nt):
    """Symmetric components of the stacks without one sub-stack each -> [g, nt] (g = 0 when the pair's data come
    from fewer than two sub-stacks).  total: the stack times its segment count; subs, wts: the sub-stacks and their
    segment counts."""
    sets = []
    for s in range(len(subs)):
        w = count - wts[s]
        if wts[s] > 0 and w > 0:
            p2, n2 = branches(((total - wts[s] * subs[s]) / w)[None, :], fs, maxlag)
            sets.append(0.5 * (p2 + n2)[0])
    return np.array(sets) if sets else np.zeros((0, nt))


def _substacks(idx):
    """Sub-stacks of the pairs idx from the day files -> (ccf [s, n, nlag], count [s, n])."""
    out, wts = [], []
    for h, gp in zip(G["days"], G["day_pairs"]):
        pos = np.clip(np.searchsorted(gp, idx), 0, max(0, gp.size - 1))
        hit = (gp[pos] == idx) if gp.size else np.zeros(len(idx), bool)
        for s in range(h["count"].shape[0]):
            a = np.zeros((len(idx), G["nlag"]))
            c = np.zeros(len(idx))
            if hit.any():
                rows, at = np.unique(pos[hit], return_inverse=True)
                a[hit] = h["ccf"][s, rows, :][at]
                c[hit] = h["count"][s, rows][at]
            out.append(a)
            wts.append(c)
    return np.array(out).reshape(len(out), len(idx), G["nlag"]), np.array(wts).reshape(len(wts), len(idx))


def measure_all(stack_path, day_files, freqs, c_ref, u_ref, p, n_cores, log=print):
    """Every pair of the stack -> dict of arrays [npair, nf]."""
    from multiprocessing import Pool

    import h5py

    with h5py.File(stack_path, "r") as h:
        npair, nlag = h["ccf"].shape
        fs, maxlag = float(h.attrs["fs"]), float(h.attrs["maxlag"])
    shared = dict(
        stack=stack_path,
        day_files=day_files,
        freqs=freqs,
        c_ref=c_ref,
        u_ref=u_ref,
        p=p,
        fs=fs,
        maxlag=maxlag,
        nlag=nlag,
    )
    nsub = 0
    for f in day_files:
        with h5py.File(f, "r") as h:
            nsub += h["count"].shape[0]
    # pairs per task: enough tasks for the cores, and the sub-stacks of a task within about 200 MB
    size = max(1, min(50, npair // (4 * n_cores) or 1, int(2e8 // (8 * max(1, nsub) * nlag))))
    chunks = [np.arange(i, min(npair, i + size)) for i in range(0, npair, size)]
    nf = len(freqs)
    out = {k: np.full((npair, nf), np.nan) for k in ("c", "sigma", "u", "u_sigma", "snr")}
    out["reason"] = np.zeros((npair, nf), np.int32)
    out["reason_u"] = np.zeros((npair, nf), np.int32)
    done = 0
    with Pool(max(1, min(n_cores, len(chunks))), initializer=_init, initargs=(shared,)) as pool:
        for idx, res in pool.imap_unordered(_chunk, chunks):
            for q, r in zip(idx, res):
                for k in out:
                    out[k][q] = r[k]
            done += len(idx)
            if done == npair or done % max(size, npair // 10) < len(idx):
                log("  pairs measured: %d / %d" % (done, npair))
    return out
