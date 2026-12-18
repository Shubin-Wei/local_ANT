"""Two-station Rayleigh phase and group velocities of every pair (lant disp, with lant.reference).

For each pair of the stack, at the measurement frequencies f (the 1-2-5 grid of lant.signal.grid_freqs in the band):
  1. one-sided signal: with disp.branch = symmetric the average of the positive and the time-reversed negative lags
     (Bensen et al. 2007); with disp.branch = stronger the one of the two with the higher signal-to-noise ratio
     (branch_snr), chosen per pair on the stack and kept for its delete-one-group stacks (step 6), for noise that
     comes mostly from one side (Bensen et al. 2007; Yang & Ritzwoller 2008); it raises the signal-to-noise ratio,
     it does not remove the apparent speed-up 1 / cos(theta) of noise arriving at an angle theta to the path;
  2. narrow-band analytic signals, Gaussian filters exp(-alpha ((f' - f) / f)^2) (FTAN; Levshin & Ritzwoller 2001),
     alpha from the distance and optionally the path length in wavelengths (alpha_for_freqs);
  3. group arrival t_g: the envelope maximum between dist / ((1 + w) U_ref) and dist / ((1 - w) U_ref), w =
     disp.group_window, U_ref the reference group velocity; a maximum on the edge of this window is no arrival;
     signal-to-noise ratio: the envelope at t_g over the rms of the filtered signal after the window (two periods
     after its end to the end of the lag window before the 1 s taper of the filter bank, at least the last 15 %);
     group velocity: t_g belongs to the instantaneous frequency of the filtered signal at the arrival, not to the
     centre of the filter (Levshin et al. 1972; Bensen et al. 2007); within each run of consecutive arrivals the
     group times are interpolated (in ln f) from the instantaneous frequencies back onto the measurement
     frequencies of that run only, U = dist / t_g; a frequency whose own arrival failed stays rejected;
  4. phase by the phase-matched filter (Herrin & Goforth 1977; FTAN): the spectrum is multiplied by exp(i Psi),
     Psi(w) = integral of t_g dw, which takes the dispersion out of the arrival, and the Gaussian-weighted sum
     around f gives its phase Phi(f); the phase travel time t_p = -(Phi - pi/4) / (2 pi f) + N / f, where pi/4 is
     the far-field phase of the 2-D Green's function in the correlation (Lin et al. 2008) and N the cycle count;
     t_g here and in step 5 is the group-time curve of step 3, at the instantaneous frequencies, as AFTAN builds
     the filter from the measured group-velocity curve (the envelope maxima at the filter centres are off by up to
     a period where the dispersion is steep, and turn the phase by up to half a cycle there);
  5. cycle count: at the lowest frequency of each run of usable frequencies, the N that brings dist / t_p closest to
     the reference; this is unambiguous when the reference is within half a branch spacing, i.e. when the path is
     at most 1 / (2 e) wavelengths long for a reference error e (disp.reference_error) (first order in e: for a
     truth e slower the strict bound is (1 - e) / (2 e); on the synthetic tests the runs starting between the two
     were as accurate as the others and constrained the shallowest layers); then N is followed to the
     next frequency with the measured group delay, w_k t_k = w_(k-1) t_(k-1) + (t_g,k + t_g,k-1) / 2 (w_k - w_(k-1))
     (AFTAN), on a grid four times finer than the measurement grid; a jump of more than disp.slip_cycles of a cycle
     ends the run, and so does a group velocity implied by c that is off the measured U (implied_u_check);
  6. error: delete-one-group jackknife over the sub-stacks of the cc step (each sub-stack left out in turn; Efron &
     Stein 1981), sigma^2 = (g - 1) / g sum (c_i - mean)^2 for groups of equal weight, the unequal-group form of
     Busing et al. (1999) otherwise (jackknife_sigma), for c and for U; it measures the repeatability over time only;
  7. quality control (every threshold in disp), for c and U separately: SNR >= snr_min; path >= min_wavelengths
     wavelengths for c (Luo et al. 2015; of the reference before the measurement, then of the measured c),
     group_min_wavelengths of the reference for U (Bensen et al. 2007); sigma <= max_jackknife_rel x the velocity; then of the
     accepted frequencies the longest consecutive run, at least min_points long, is the pair's curve (one segment
     per pair, as the manual of EGFAnalysisTimeFreq advises).  The cycle count and the phase tracking concern c
     only; U needs no cycle count.
Every rejected value keeps its reasons (REASONS, a bit mask): reason for c, reason_u for U.
"""

import json

import numpy as np
from scipy.signal import find_peaks
from scipy.special import hankel2

from .correlate import apply_notches
from .signal import analytic_bank, branches, runs_of, taper_samples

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


def alpha_for_freqs(dist, freqs, c_ref, mode="wavelength", *, isolated=False):
    """Filter width alpha at each frequency.

    Distance mode uses the EGFAnalysisTimeFreq table in both passes. In wavelength mode,
    s = max(1, N_lambda / 3) controls alpha. The first bank uses 5 sqrt(s) to locate the
    arrival. On the isolated signal, 5 s gives better frequency resolution for long paths.
    Both banks respect the distance floor and a maximum alpha of 50.
    """
    freqs = np.asarray(freqs, float)
    base = float(alpha_of(dist))
    if mode == "distance":
        return np.full(freqs.shape, base, dtype=float)
    if mode != "wavelength":
        raise ValueError(f"unknown alpha_mode {mode!r}; expected 'wavelength' or 'distance'")
    c_arr = np.asarray(c_ref, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        n_wl = np.where(np.isfinite(c_arr) & (c_arr > 0), dist * freqs / c_arr, 3.0)
    scale = np.maximum(n_wl, 3.0) / 3.0
    scaled = 5.0 * (scale if isolated else np.sqrt(scale))
    return np.clip(np.maximum(base, scaled), 5.0, 50.0)


def hankel_correct(c, freqs, dist, n_iter=4):
    """Exact finite-distance Hankel phase correction for the far-field pi/4 approximation.

    Solves kr = kr_est + arg(H0^(2)(kr) * conj(sqrt(2/(pi kr)) exp(-i (kr - pi/4)))) by fixed-point iteration
    (cf. Bensen et al. 2007; cwt_picking).  Lowers c by ~0.08% at 2 wavelengths and vanishes as (kr)^(-2).
    """
    c_arr = np.asarray(c, float)
    f_arr = np.asarray(freqs, float)
    out = c_arr.copy()
    ok = np.isfinite(c_arr) & (c_arr > 0) & np.isfinite(f_arr) & (f_arr > 0)
    if not np.any(ok):
        return out
    kr_est = 2.0 * np.pi * np.broadcast_to(f_arr, c_arr.shape)[ok] * dist / c_arr[ok]
    kr = kr_est.copy()
    for _ in range(n_iter):
        exact = hankel2(0, kr)
        far = np.sqrt(2.0 / (np.pi * kr)) * np.exp(-1j * (kr - np.pi / 4.0))
        kr = kr_est + np.angle(exact * np.conj(far))
    out[ok] = 2.0 * np.pi * np.broadcast_to(f_arr, c_arr.shape)[ok] * dist / kr
    return out


PHI0 = np.pi / 4
FINE = 4  # phase tracked on a grid FINE times denser than the measurement grid
IMPLIED_U_TOL = 0.3  # a run of c ends where c / (1 - d ln c / d ln f) is off the measured U by more than this fraction

REASONS = {
    "no_data": 1,
    "no_reference": 2,
    "path_short": 4,
    "no_arrival": 8,
    "snr": 16,
    "cycle_ambiguous": 32,
    "phase_slip": 64,
    "jackknife": 128,
    "short_run": 256,
    "not_longest_run": 512,
}


def matched_phase(sig, fs, ffine, tg_fine, alpha, phi0=PHI0, taper_s=1.0):
    """Phase travel times (cycle count 0) at ffine of the one-sided signals sig [n, nt] (t = 0 first), with the
    phase-matched filter of the group delays tg_fine -> [n, nf].  alpha may be scalar or [len(ffine)]."""
    sig = np.atleast_2d(sig)
    nt = sig.shape[-1]
    w = np.ones(nt)
    ntap = taper_samples(nt, fs, taper_s)
    w[-ntap:] = 0.5 + 0.5 * np.cos(np.pi * np.arange(ntap) / ntap)
    nfft = int(2 ** np.ceil(np.log2(max(4 * nt, 4096))))
    X = np.fft.rfft(sig * w, n=nfft, axis=-1)
    f = np.fft.rfftfreq(nfft, 1 / fs)
    tg = np.interp(f, ffine, tg_fine)
    psi = 2 * np.pi * np.concatenate([[0.0], np.cumsum(0.5 * (tg[1:] + tg[:-1]) * np.diff(f))])
    psi_c = np.interp(ffine, f, psi)
    tp = np.full((len(sig), len(ffine)), np.nan)
    alphas = np.broadcast_to(np.asarray(alpha, float), (len(ffine),))
    df = f[1]
    for k, (fc, a) in enumerate(zip(ffine, alphas)):
        half = np.sqrt(20.0 / a)  # the Gaussian is below 2e-9 beyond
        i0, i1 = max(1, int(fc * (1 - half) / df)), min(len(f), int(fc * (1 + half) / df) + 2)
        g = np.exp(-a * ((f[i0:i1] - fc) / fc) ** 2)
        z = np.sum(X[:, i0:i1] * g * np.exp(1j * (psi[i0:i1] - psi_c[k])), axis=-1)
        ok = z != 0
        tp[ok, k] = -(np.angle(z[ok]) - phi0) / (2 * np.pi * fc)
    return tp


def phase_match_isolate(sigs, fs, f_run, tg_run, alpha_lo, alpha_hi, fsnr=0.2, fmatch=1.5, taper_s=1.0):
    """Two-pass AFTAN phase-matched time-domain isolation (Levshin & Ritzwoller 2001).

    Equalizes the dispersion on sigs [n, nt] (row 0: full stack, rows 1:: jackknife subsets) using tg_run(f_run),
    isolates the collapsed fundamental-mode pulse around tg0 in the time domain with a scale-invariant tgauss
    window derived from row 0, and reverses the phase equalization.  The frequency-domain flat-top window covers
    [f_run[0] - margin_lo, f_run[-1] + margin_hi] with cosine roll-off strictly outside so pass-2 instantaneous
    frequencies at the band edges do not shrink inward.
    """
    sigs = np.atleast_2d(sigs)
    nt = sigs.shape[-1]
    w = np.ones(nt)
    ntap = taper_samples(nt, fs, taper_s)
    w[-ntap:] = 0.5 + 0.5 * np.cos(np.pi * np.arange(ntap) / ntap)
    nfft = int(2 ** np.ceil(np.log2(max(4 * nt, 4096))))
    X = np.fft.rfft(sigs * w, n=nfft, axis=-1)
    f = np.fft.rfftfreq(nfft, 1 / fs)
    df = f[1]
    f_lo, f_hi = float(f_run[0]), float(f_run[-1])
    f0 = np.sqrt(f_lo * f_hi)
    tg_f = np.interp(np.log(np.maximum(f, df)), np.log(f_run), tg_run)
    tg0 = float(np.interp(np.log(f0), np.log(f_run), tg_run))
    d_tg = tg_f - tg0
    psi = 2 * np.pi * np.concatenate([[0.0], np.cumsum(0.5 * (d_tg[1:] + d_tg[:-1]) * np.diff(f))])
    psi -= float(np.interp(f0, f, psi))

    margin_lo = f_lo * np.sqrt(0.5 / alpha_lo)
    margin_hi = f_hi * np.sqrt(0.5 / alpha_hi)
    w_lo = max(8 * df, 0.5 * margin_lo)
    w_hi = max(8 * df, 0.5 * margin_hi)
    f2 = max(df, f_lo - margin_lo)
    f1 = max(0.0, f2 - w_lo)
    f3 = min(f[-1], f_hi + margin_hi)
    f4 = min(f[-1], f3 + w_hi)
    amp = np.ones_like(f)
    if f2 > f1:
        m = (f >= f1) & (f < f2)
        amp[m] = 0.5 * (1.0 - np.cos(np.pi * (f[m] - f1) / (f2 - f1)))
    amp[f < f1] = 0.0
    if f4 > f3:
        m = (f > f3) & (f <= f4)
        amp[m] = 0.5 * (1.0 + np.cos(np.pi * (f[m] - f3) / (f4 - f3)))
    amp[f > f4] = 0.0

    nf_r = len(f)
    Z = np.zeros((len(sigs), nfft), np.complex128)
    Z[:, 1 : nf_r - 1] = 2.0 * X[:, 1:-1] * amp[None, 1:-1] * np.exp(1j * psi[None, 1:-1])
    Z[:, 0] = X[:, 0] * amp[0]
    Z[:, nf_r - 1] = X[:, -1] * amp[-1] * np.exp(1j * psi[-1])
    eq = np.fft.ifft(Z, axis=-1)
    env = np.abs(eq[0, :nt])

    bw = max(f_hi - f_lo, 0.5 * f0)
    min_half_s = max(1.0 / bw, 0.5 / f0)
    srch_s = min(0.15 * tg0, max(1.5 / f0, 1.5 / bw))
    i0 = max(1, int(np.floor((tg0 - srch_s) * fs)))
    i1 = min(nt - 2, int(np.ceil((tg0 + srch_s) * fs)))
    ism = i0 + int(np.argmax(env[i0 : i1 + 1])) if i1 >= i0 else int(np.clip(round(tg0 * fs), 1, nt - 2))
    sm = float(env[ism])
    if sm <= 0:
        return sigs.copy()

    min_samp = max(2, int(round(min_half_s * fs)))
    left_mins = [
        i
        for i in range(ism - 1, 0, -1)
        if env[i] <= env[i - 1] and env[i] <= env[i + 1] and (env[i] < env[i - 1] or env[i] < env[i + 1])
    ]
    right_mins = [
        i
        for i in range(ism + 1, nt - 1)
        if env[i] <= env[i - 1] and env[i] <= env[i + 1] and (env[i] < env[i - 1] or env[i] < env[i + 1])
    ]
    nnnl = nnl = 0
    for idx_m, pos in enumerate(left_mins):
        if ism - pos >= min_samp and env[pos] < fsnr * sm:
            nnnl = pos
            nnl = left_mins[idx_m + 1] if idx_m + 1 < len(left_mins) else 0
            break
    nnr = nnnr = 0
    for idx_m, pos in enumerate(right_mins):
        if pos - ism >= min_samp and env[pos] < fsnr * sm:
            nnr = pos
            nnnr = right_mins[idx_m + 1] if idx_m + 1 < len(right_mins) else nt - 1
            break
    if nnnl > 0 and nnr > 0:
        nn = min(ism - nnnl, nnr - ism)
        nnn = max(min(nnnl - nnl, nnnr - nnr), min_samp)
    elif nnnl > 0:
        nn, nnn = ism - nnnl, max(nnnl - nnl, min_samp)
    elif nnr > 0:
        nn, nnn = nnr - ism, max(nnnr - nnr, min_samp)
    else:
        nn, nnn = int(round(1.5 * min_samp)), min_samp

    nn_e = int(round(nn * fmatch))
    sigma = max(float(min_samp), nnn * fmatch)
    idx = np.arange(nt)
    win_t = np.ones(nt)
    left_edge = max(0, ism - nn_e)
    right_edge = min(nt - 1, ism + nn_e)
    if left_edge > 0:
        win_t[:left_edge] = np.exp(-0.5 * ((idx[:left_edge] - left_edge) / sigma) ** 2)
    if right_edge < nt - 1:
        win_t[right_edge + 1 :] = np.exp(-0.5 * ((idx[right_edge + 1 :] - right_edge) / sigma) ** 2)

    eq_win = np.zeros((len(sigs), nfft), np.complex128)
    eq_win[:, :nt] = eq[:, :nt] * win_t[None, :]
    Z_back = np.fft.fft(eq_win, axis=-1)
    X_clean = np.zeros((len(sigs), nf_r), np.complex128)
    X_clean[:, 1:-1] = 0.5 * Z_back[:, 1 : nf_r - 1] * np.exp(-1j * psi[None, 1:-1])
    X_clean[:, 0] = np.real(Z_back[:, 0])
    X_clean[:, -1] = np.real(Z_back[:, nf_r - 1] * np.exp(-1j * psi[-1]))
    return np.fft.irfft(X_clean, n=nfft, axis=-1)[:, :nt]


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


def instantaneous_frequency(an, j, fs, frac=0.0):
    """Instantaneous frequency (Hz) of a narrow-band analytic signal at sample j + frac: linear interpolation of the
    two one-sample phase steps around j, each unwrapped to (-pi, pi] (AFTAN's fmax, unambiguous up to fs / 2)."""
    d1 = np.angle(an[j] * np.conj(an[j - 1]))
    d2 = np.angle(an[j + 1] * np.conj(an[j]))
    return float(0.5 * (d1 + d2) + frac * (d2 - d1)) * fs / (2 * np.pi)


def _valid_inst_freq(fi, fc, alpha):
    """True when instantaneous frequency fi is positive and within the Gaussian filter passband around fc."""
    return bool(np.isfinite(fi) and fi > 0 and abs(fi / fc - 1.0) <= min(0.5, np.sqrt(2.0 / alpha)))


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
        inside = np.zeros(len(freqs), bool)  # within this run, as the measurement frequencies it was measured at
        inside[k0:k1] = (freqs[k0:k1] >= fi[0]) & (freqs[k0:k1] <= fi[-1])
        out[inside] = np.interp(np.log(freqs[inside]), np.log(fi), t)
    return out


def dp_group_arrivals(
    an,
    fs,
    dist,
    freqs,
    alphas,
    u_ref,
    mask,
    window,
    *,
    ref_penalty=2.0,
    step_weight=10.0,
    rise_weight=4.0,
    slow_factor=0.5,
):
    """Track a continuous group-arrival ridge across frequencies via dynamic programming.

    Searches interior envelope maxima inside an asymmetric corridor around u_ref (wider on the slow side for
    sedimentary basins) and scores paths by amplitude, proximity to +-window of u_ref, and log-velocity continuity.
    Returns (tg, f_inst, j_out) of length len(freqs).
    """
    nf, nt = an.shape[0], an.shape[1]
    env = np.abs(an)
    cands = [[] for _ in range(nf)]
    for k in np.where(mask)[0]:
        if not np.isfinite(u_ref[k]) or u_ref[k] <= 0:
            continue
        t_lo = dist / ((1.0 + window) * u_ref[k])
        t_hi = dist / (max(slow_factor, 1.0 - 2.0 * window) * u_ref[k])
        i0 = max(1, int(np.floor(t_lo * fs)))
        i1 = min(nt - 2, int(np.ceil(t_hi * fs)))
        if i1 - i0 < 2:
            continue
        pks = find_peaks(env[k, i0 : i1 + 1])[0] + i0
        if not pks.size:
            continue
        if pks.size > 6:
            pks = pks[np.argsort(env[k, pks])[::-1][:6]]
        max_pk = float(env[k, pks].max())
        vp = []
        for j in pks:
            y0, y1, y2 = env[k, j - 1], env[k, j], env[k, j + 1]
            den = y0 - 2 * y1 + y2
            frac = 0.5 * (y0 - y2) / den if den < 0 else 0.0
            t_pk = (j + frac) / fs
            if abs((dist / t_pk) / u_ref[k] - 1.0) > window and env[k, j] < 0.25 * max_pk:
                continue
            fi = instantaneous_frequency(an[k], j, fs, frac)
            if _valid_inst_freq(fi, freqs[k], alphas[k]):
                vp.append((int(j), t_pk, fi, float(env[k, j])))
        cands[k] = vp

    tg = np.full(nf, np.nan)
    fi_out = np.full(nf, np.nan)
    j_out = np.full(nf, -1, int)
    for start, end in runs_of([len(c) > 0 for c in cands]):
        back, prev = [], None
        for k in range(start, end):
            ck = cands[k]
            amps = np.array([x[3] for x in ck])
            us = dist / np.array([x[1] for x in ck])
            rel_dev = np.abs(us / u_ref[k] - 1.0)
            score = amps / (amps.max() + 1e-30) - ref_penalty * np.maximum(rel_dev - window, 0.0) ** 2
            if prev is not None:
                prev_us = np.array([dist / x[1] for x in cands[k - 1]])
                dlnu = np.log(us[:, None] / prev_us[None, :])
                paths = prev[None, :] - step_weight * dlnu**2 - rise_weight * np.maximum(dlnu, 0.0) ** 2
                back.append(np.argmax(paths, axis=1))
                score = score + paths[np.arange(len(ck)), back[-1]]
            prev = score
        best = int(np.argmax(prev))
        for k in range(end - 1, start - 1, -1):
            j_out[k], tg[k], fi_out[k], _ = cands[k][best]
            if k > start:
                best = back.pop()[best]
    return tg, fi_out, j_out


def _arrivals(an, fs, dist, u_ref, window, ks, freqs=None, alphas=None):
    """Group times and instantaneous frequencies at the filter indices ks of one analytic bank [nf, nt]."""
    tg, fi = np.full(an.shape[0], np.nan), np.full(an.shape[0], np.nan)
    env = np.abs(an)
    for k in ks:
        t, j = group_arrival(env[k], fs, dist, u_ref[k], window)
        if j > 0:
            f_val = instantaneous_frequency(an[k], j, fs, t * fs - j)
            if freqs is not None and alphas is not None and not _valid_inst_freq(f_val, freqs[k], alphas[k]):
                continue
            tg[k], fi[k] = t, f_val
    return tg, fi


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


def branch_snr(pos, neg, dist, fs, vel, f_low):
    """Signal-to-noise ratio of the positive lags pos and the time-reversed negative lags neg [n, nt] of pairs dist
    [n] km apart -> (snr_pos [n], snr_neg [n]): the largest |amplitude| between the arrivals of the velocities vel =
    (fastest, slowest) over the rms after that window (two periods of f_low after its end to the end of the lag
    window, at least the last 15 %), the windows of measure_pair (Bensen et al. 2007)."""
    t = np.arange(pos.shape[-1]) / fs
    d = np.atleast_1d(np.asarray(dist, float))[:, None]
    end = d / vel[1]
    sig = (t >= d / vel[0] - 0.5 / fs) & (t <= end + 0.5 / fs)  # at least one sample
    noise = t > np.minimum(end + 2.0 / f_low, 0.85 * t[-1])

    def snr(y):
        rms = np.sqrt(np.sum(np.where(noise, y, 0.0) ** 2, axis=-1) / noise.sum(axis=-1))
        return np.max(np.where(sig, np.abs(y), 0.0), axis=-1) / (rms + 1e-30)

    return snr(pos), snr(neg)


SIDES = {0: (0.5, 0.5), 1: (1.0, 0.0), -1: (0.0, 1.0)}  # side: weights of the positive and the negative lags


def side_of(pos, neg, dist, fs, vel, f_low, branch):
    """Branch measured for a pair (one-sided pos, neg [nt]): 0 the symmetric component, or with branch = stronger 1
    (positive lags) or -1 (negative lags), the one with the higher branch_snr."""
    if branch == "symmetric":
        return 0
    sp, sn = branch_snr(pos[None], neg[None], dist, fs, vel, f_low)
    return 1 if sp[0] >= sn[0] else -1


def one_sided(pos, neg, side):
    a, b = SIDES[side]
    return a * pos + b * neg


def noise_window(nt, fs, t_end):
    """Samples of the noise of the SNR in a filtered branch of nt samples: after t_end (s), at least the last 15 % of
    the branch, up to the cosine taper of analytic_bank, which would lower the noise."""
    t = np.arange(nt) / fs
    t_free = t[nt - taper_samples(nt, fs) - 1]
    return (t > min(t_end, 0.85 * t_free)) & (t <= t_free)


def jackknife_sigma(values, estimate, shares=None):
    """Delete-one-group jackknife standard deviation of `estimate` from the values without each group, values [g, n].

    shares [g]: the fraction of the stack's weight each left-out group carried (None: equal groups, the usual
    (g-1)/g sum (v_i - mean)^2).  Unequal groups (days of different length, robust weights): Busing, Meijer & van der
    Leeden (1999, Stat. Comput. 9, 3-8), with h_i = 1/p_i the pseudovalues q_i = h_i e - (h_i - 1) v_i, their mean
    e_J = sum p_i q_i, and sigma^2 = (1/g) sum (q_i - e_J)^2 / (h_i - 1); for equal shares it is the usual formula."""
    g = len(values)
    if shares is None:
        return np.sqrt((g - 1) / g * np.sum((values - values.mean(axis=0)) ** 2, axis=0))
    p = np.asarray(shares, np.float64)[:, None]
    h1 = (1 - p) / p  # h_i - 1
    d = estimate - values
    dev = h1 * d - np.sum((1 - p) * d, axis=0)  # q_i - e_J
    return np.sqrt(np.mean(dev**2 / h1, axis=0))


def measure_pair(sym, subsets, dist, fs, freqs, c_ref, u_ref, p, shares=None):
    """One pair.  sym: one-sided signal of the stack (symmetric component or one branch, one_sided); subsets: those
    of the delete-one-group stacks [g, nt]; shares: the fraction of the stack's weight in each left-out group (None:
    equal, jackknife_sigma); p: the disp settings.  -> dict of arrays over freqs: c, sigma, reason (phase), u, u_sigma, reason_u
    (group), snr."""
    nf = len(freqs)
    out = empty_result(nf)
    R = REASONS
    have_ref = np.isfinite(c_ref) & np.isfinite(u_ref)
    out["reason"][~have_ref] |= R["no_reference"]
    short = dist < p["min_wavelengths"] * c_ref / freqs
    out["reason"][have_ref & short] |= R["path_short"]
    alphas = alpha_for_freqs(dist, freqs, c_ref, p.get("alpha_mode", "wavelength"))
    an = analytic_bank(sym[None, :], fs, freqs, alphas)[0]
    env = np.abs(an)
    nt = sym.size
    tg, f_inst, j_arr = dp_group_arrivals(an, fs, dist, freqs, alphas, u_ref, have_ref & ~short, p["group_window"])
    for k in np.where(have_ref & ~short)[0]:
        j = j_arr[k]
        if j < 0:
            out["reason"][k] |= R["no_arrival"]
            continue
        t_end = max(dist / ((1 - p["group_window"]) * u_ref[k]), tg[k]) + 2.0 / freqs[k]
        noise = np.sqrt(np.mean(np.real(an[k, noise_window(nt, fs, t_end)]) ** 2)) + 1e-30
        out["snr"][k] = env[k, j] / noise
        if out["snr"][k] < p["snr_min"]:
            out["reason"][k] |= R["snr"]
    usable = out["reason"] == 0
    all_sigs = np.vstack([sym[None, :], subsets]) if len(subsets) else sym[None, :]
    tg2, fi2 = tg.copy(), f_inst.copy()
    iso_runs = {}
    final_alphas = alphas
    if p.get("phase_match_isolate", True):
        final_alphas = alpha_for_freqs(dist, freqs, c_ref, p.get("alpha_mode", "wavelength"), isolated=True)
        tgu1 = group_times(freqs, np.where(usable, f_inst, np.nan), np.where(usable, tg, np.nan))
        for k0, k1 in runs_of(usable):
            if k1 - k0 < 2:
                continue
            g = np.isfinite(tgu1[k0:k1])
            tg_r = tgu1[k0:k1] if g.sum() >= 2 else tg[k0:k1]
            g = np.isfinite(tg_r)
            if g.sum() < 2:
                continue
            iso = phase_match_isolate(all_sigs, fs, freqs[k0:k1][g], tg_r[g], alphas[k0], alphas[k1 - 1])
            iso_runs[(k0, k1)] = iso
            # A narrower second bank resolves variation with frequency after time isolation.
            a2 = final_alphas[k0:k1]
            an2 = analytic_bank(iso[0:1], fs, freqs[k0:k1], a2)[0]
            t2, f2, _ = dp_group_arrivals(
                an2, fs, dist, freqs[k0:k1], a2, u_ref[k0:k1], np.ones(k1 - k0, dtype=bool), p["group_window"]
            )
            valid = np.isfinite(t2)
            tg2[k0:k1][valid] = t2[valid]
            fi2[k0:k1][valid] = f2[valid]
    tgu = _group(
        out,
        sym,
        subsets,
        dist,
        fs,
        freqs,
        c_ref,
        u_ref,
        p,
        tg2,
        fi2,
        usable,
        alphas=final_alphas,
        iso_runs=iso_runs,
        tg_center=tg2,
        shares=shares,
    )
    for k0, k1 in runs_of(usable):
        if k1 - k0 < p["min_points"]:
            out["reason"][k0:k1] |= R["short_run"]
            continue
        ek0, ek1 = k0, k1
        cov = np.isfinite(tgu[k0:k1])
        if cov.sum() >= 2:
            idx_c = np.where(cov)[0]
            ek0 = k0 + max(0, int(idx_c[0]) - 1)
            ek1 = k0 + min(k1 - k0, int(idx_c[-1]) + 2)
            if ek0 > k0:
                out["reason"][k0:ek0] |= R["no_arrival"]
            if ek1 < k1:
                out["reason"][ek1:k1] |= R["no_arrival"]
            if ek1 - ek0 < p["min_points"]:
                out["reason"][ek0:ek1] |= R["short_run"]
                continue
        tg_anchor = tgu[ek0] if np.isfinite(tgu[ek0]) else tg2[ek0]
        u_dev = abs((dist / tg_anchor) / u_ref[ek0] - 1.0) if (np.isfinite(tg_anchor) and tg_anchor > 0) else np.inf
        if u_dev > p["group_window"] or dist * freqs[ek0] / c_ref[ek0] > 1.0 / (2.0 * p["reference_error"]):
            out["reason"][ek0:ek1] |= R["cycle_ambiguous"]
            continue
        n = ek1 - ek0  # FINE - 1 frequencies, evenly in ln f, between neighbouring measurement frequencies
        ffine = np.exp(np.interp(np.arange((n - 1) * FINE + 1) / FINE, np.arange(n), np.log(freqs[ek0:ek1])))
        g = np.isfinite(tgu[ek0:ek1])  # the group times of step 3; at the run's ends nearest-value extension
        tg_run = tgu[ek0:ek1] if g.sum() >= 2 else tg2[ek0:ek1]
        g = np.isfinite(tg_run)
        tgf = np.interp(np.log(ffine), np.log(freqs[ek0:ek1][g]), tg_run[g])
        afine = np.interp(np.log(ffine), np.log(freqs[ek0:ek1]), final_alphas[ek0:ek1])
        sig_set = iso_runs.get((k0, k1), all_sigs)
        tp0 = matched_phase(sig_set, fs, ffine, tgf, afine)
        tp = track(tp0[0], ffine, tgf, dist, c_ref[ek0], p["slip_cycles"])
        at = np.arange(ek1 - ek0) * FINE  # the measurement frequencies on the fine grid
        c = hankel_correct(dist / tp[at], freqs[ek0:ek1], dist)
        out["reason"][ek0:ek1][~np.isfinite(c)] |= R["phase_slip"]
        out["c"][ek0:ek1] = c
        if len(subsets) >= 3:
            T = 1.0 / ffine[at]
            tj = tp0[1:, at]
            tj = tj + np.round((tp[at][None, :] - tj) / T) * T  # each delete-one-group value on the stack's cycle
            cj = hankel_correct(dist / tj, freqs[ek0:ek1][None, :], dist)
            out["sigma"][ek0:ek1] = jackknife_sigma(cj, c, shares)
    ok = np.isfinite(out["c"]) & (out["reason"] == 0)
    with np.errstate(invalid="ignore"):
        lam_short = ok & (dist < p["min_wavelengths"] * out["c"] / freqs)
        out["reason"][lam_short] |= R["path_short"]
        if p["max_jackknife_rel"] is not None:
            bad = ok & ~(out["sigma"] <= p["max_jackknife_rel"] * out["c"])
            out["reason"][bad] |= R["jackknife"]
    implied_u_check(out, freqs)
    ok = np.isfinite(out["c"]) & (out["reason"] == 0)
    _one_run(ok, out["snr"], p["min_points"], out["reason"])
    return out


def implied_u_check(out, freqs):
    """A cycle slip within a run bends c: the group velocity it implies, c / (1 - d ln c / d ln f) (Bensen et al. 2007,
    eq. 7), leaves the measured U.  Each run of accepted c is rejected (phase_slip) from the first frequency where the
    two differ by more than IMPLIED_U_TOL (the consistency check of ftan-ambient-noise-picking); where U is missing
    nothing is tested."""
    ok = np.isfinite(out["c"]) & (out["reason"] == 0)
    for k0, k1 in runs_of(ok):
        if k1 - k0 >= 3:
            c = out["c"][k0:k1]
            with np.errstate(divide="ignore", invalid="ignore"):
                bad = (
                    np.abs(c / (1 - np.gradient(np.log(c), np.log(freqs[k0:k1]))) / out["u"][k0:k1] - 1) > IMPLIED_U_TOL
                )
            if bad.any():
                out["reason"][k0 + np.argmax(bad) : k1] |= REASONS["phase_slip"]


def empty_result(nf, reason=0):
    return dict(
        c=np.full(nf, np.nan),
        sigma=np.full(nf, np.nan),
        reason=np.full(nf, reason, np.int32),
        u=np.full(nf, np.nan),
        u_sigma=np.full(nf, np.nan),
        reason_u=np.full(nf, reason, np.int32),
        snr=np.full(nf, np.nan),
        side=0,
    )


def _group(
    out,
    sym,
    subsets,
    dist,
    fs,
    freqs,
    c_ref,
    u_ref,
    p,
    tg,
    f_inst,
    usable,
    alphas=None,
    iso_runs=None,
    tg_center=None,
    shares=None,
):
    """Group velocity U and its quality control (step 3 and 7 for U), into out["u"], out["u_sigma"],
    out["reason_u"] -> the group times at freqs (from the instantaneous frequencies; NaN where not covered)."""
    R = REASONS
    if alphas is None:
        alphas = alpha_for_freqs(dist, freqs, c_ref, p.get("alpha_mode", "wavelength"))
    reason = out["reason"].copy()  # the reasons common to c and U so far
    tgc = np.where(usable, tg, np.nan)
    tgu = group_times(freqs, np.where(usable, f_inst, np.nan), tgc)
    covered = np.isfinite(tgu)
    # a frequency of a run that its instantaneous frequencies do not reach has no group time; one whose own arrival
    # failed (SNR, none in the window) is rejected already (interpolated from its neighbours, such values were off by
    # 6.5 % in the median on the benchmark's line with structures, the others by 2.5 %)
    reason[~covered & (reason == 0)] |= R["no_arrival"]
    reason[dist < p["group_min_wavelengths"] * c_ref / freqs] |= R["path_short"]
    with np.errstate(divide="ignore", invalid="ignore"):
        u = dist / tgu
    out["u"] = u
    if len(subsets) >= 3 and covered.any():
        nsub = len(subsets)
        tj_all = np.full((nsub, len(freqs)), np.nan)
        fj_all = np.full((nsub, len(freqs)), np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            u_jk = (
                np.where(np.isfinite(tg_center) & (tg_center > 0), dist / tg_center, u_ref)
                if tg_center is not None
                else u_ref
            )
        if iso_runs:
            for (k0, k1), iso in iso_runs.items():
                ks_run = np.where(usable[k0:k1])[0]
                if not ks_run.size:
                    continue
                for g0, an in _group_banks(iso[1:], fs, freqs[k0:k1], alphas[k0:k1]):
                    for g, bank in enumerate(an, start=g0):
                        tj_r, fj_r = _arrivals(
                            bank, fs, dist, u_jk[k0:k1], p["group_window"], ks_run, freqs[k0:k1], alphas[k0:k1]
                        )
                        tj_all[g, k0:k1] = tj_r
                        fj_all[g, k0:k1] = fj_r
                    del bank, an  # free this batch before the next one is made
        else:
            ks = np.where(usable)[0]
            for g0, an in _group_banks(np.asarray(subsets), fs, freqs, alphas):
                for g, bank in enumerate(an, start=g0):
                    tj_all[g], fj_all[g] = _arrivals(bank, fs, dist, u_jk, p["group_window"], ks, freqs, alphas)
                del bank, an
        uj = np.empty((nsub, len(freqs)))
        for g in range(nsub):
            with np.errstate(divide="ignore", invalid="ignore"):
                uj[g] = dist / group_times(freqs, fj_all[g], tj_all[g])
        with np.errstate(invalid="ignore"):
            out["u_sigma"] = jackknife_sigma(uj, u, shares)
    if p["max_jackknife_rel"] is not None:
        with np.errstate(invalid="ignore"):
            bad = covered & (reason == 0) & ~(out["u_sigma"] <= p["max_jackknife_rel"] * u)
        reason[bad] |= R["jackknife"]
    _one_run(covered & (reason == 0), out["snr"], p["min_points"], reason)
    out["reason_u"] = reason
    return tgu


GROUP_BANK_BYTES = 64 * 1024**2  # filter-bank output of the delete-one-group signals held at a time per worker


def _group_banks(signals, fs, freqs, alphas):
    """analytic_bank of the delete-one-group signals in batches of at most GROUP_BANK_BYTES -> (first index, bank)."""
    batch = max(1, GROUP_BANK_BYTES // (len(freqs) * signals.shape[-1] * 16))
    for start in range(0, len(signals), batch):
        yield start, analytic_bank(signals[start : start + batch], fs, freqs, alphas[None, :])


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
    # the stack stays open in the worker; the day files are opened when a task needs them (a worker holding every
    # day of a long survey open would run out of file handles), their pair indices read once
    G["stack_file"] = h5py.File(G["stack"], "r")
    G["has_weights"] = "weights" in G["stack_file"]
    G["notches"] = json.loads(G["stack_file"].attrs.get("notches_hz", "[]"))
    G["day_pairs"], G["day_subs"] = [], []
    for f in G["day_files"]:
        with h5py.File(f, "r") as h:
            G["day_pairs"].append(h["pair"][:])
            G["day_subs"].append(h["count"].shape[0])


def _chunk(idx):
    """Measure the pairs idx (increasing indices of the stack)."""
    fs, maxlag = G["fs"], G["maxlag"]
    h = G["stack_file"]
    x = h["ccf"][idx].astype(np.float64)
    dist = h["dist_km"][idx]
    subs, wts = _substacks(idx)
    if G["notches"] and subs.size:  # the sub-stacks get the notches of the stack (lant cc, cc.notch_hz)
        subs = apply_notches(subs, fs, G["notches"])
    if G["has_weights"]:  # robust stack (lant cc): the jackknife removes each sub-stack with its stack weight
        wts = h["weights"][:, idx].astype(np.float64)
    w_tot = wts.sum(axis=0)  # linear: the segment count of the stack
    total = x * w_tot[:, None]
    res = []
    for q in range(len(idx)):  # pairs with data only (measure_all)
        pos, neg = branches(x[q : q + 1], fs, maxlag)
        side = side_of(pos[0], neg[0], dist[q], fs, G["vel"], G["freqs"][0], G["p"]["branch"])
        sym = one_sided(pos[0], neg[0], side)
        sets = delete_one_stacks(total[q], w_tot[q], subs[:, q], wts[:, q], fs, maxlag, sym.size, side)
        cr, ur = (r[idx[q]] if r.ndim == 2 else r for r in (G["c_ref"], G["u_ref"]))  # one per pair: 3-D model
        left = (wts[:, q] > 0) & (wts[:, q] < w_tot[q])  # the groups delete_one_stacks leaves out
        res.append(measure_pair(sym, sets, dist[q], fs, G["freqs"], cr, ur, G["p"], wts[left, q] / w_tot[q]))
        res[-1]["side"] = side
    return idx, res


def delete_one_stacks(total, count, subs, wts, fs, maxlag, nt, side=0):
    """One-sided signals (side as chosen on the stack, one_sided) of the stacks without one sub-stack each -> [g, nt]
    (g = 0 when the pair's data come from fewer than two sub-stacks).  total: the stack times its segment count;
    subs, wts: the sub-stacks and their segment counts."""
    sets = []
    for s in range(len(subs)):
        w = count - wts[s]
        if wts[s] > 0 and w > 0:
            p2, n2 = branches(((total - wts[s] * subs[s]) / w)[None, :], fs, maxlag)
            sets.append(one_sided(p2[0], n2[0], side))
    return np.array(sets) if sets else np.zeros((0, nt))


def _substacks(idx):
    """Sub-stacks of the pairs idx from the day files -> (ccf [s, n, nlag], count [s, n])."""
    import h5py

    out, wts = [], []
    for f, gp, nsub in zip(G["day_files"], G["day_pairs"], G["day_subs"]):
        pos = np.clip(np.searchsorted(gp, idx), 0, max(0, gp.size - 1))
        hit = (gp[pos] == idx) if gp.size else np.zeros(len(idx), bool)
        a = np.zeros((nsub, len(idx), G["nlag"]))
        c = np.zeros((nsub, len(idx)))
        if hit.any():
            rows, at = np.unique(pos[hit], return_inverse=True)
            with h5py.File(f, "r") as h:
                a[:, hit] = h["ccf"][:, rows, :][:, at]
                c[:, hit] = h["count"][:, rows][:, at]
        out += list(a)
        wts += list(c)
    return np.array(out).reshape(len(out), len(idx), G["nlag"]), np.array(wts).reshape(len(wts), len(idx))


def measure_all(stack_path, day_files, freqs, c_ref, u_ref, p, vel, n_cores, log=print):
    """Every pair of the stack -> dict of arrays [npair, nf], and side [npair] (the branch measured, side_of); vel:
    (fastest, slowest) velocity, the signal window of disp.branch = stronger."""
    from concurrent.futures import as_completed

    import h5py

    from .resources import processes

    with h5py.File(stack_path, "r") as h:
        npair, nlag = h["ccf"].shape
        fs, maxlag = float(h.attrs["fs"]), float(h.attrs["maxlag"])
        have = np.flatnonzero(h["count"][:] > 0)  # the pairs with data; the others: no_data
    shared = dict(
        stack=stack_path,
        day_files=day_files,
        freqs=freqs,
        c_ref=c_ref,
        u_ref=u_ref,
        p=p,
        vel=vel,
        fs=fs,
        maxlag=maxlag,
        nlag=nlag,
    )
    nsub = 0
    for f in day_files:
        with h5py.File(f, "r") as h:
            nsub += h["count"].shape[0]
    # pairs per task: enough tasks for the cores, and the sub-stacks of a task within about 200 MB
    size = max(1, min(50, have.size // (4 * n_cores) or 1, int(2e8 // (8 * max(1, nsub) * nlag))))
    chunks = [have[i : i + size] for i in range(0, have.size, size)]
    nf = len(freqs)
    out = {k: np.full((npair, nf), np.nan) for k in ("c", "sigma", "u", "u_sigma", "snr")}
    out["reason"] = np.full((npair, nf), REASONS["no_data"], np.int32)
    out["reason"][have] = 0
    out["reason_u"] = out["reason"].copy()
    out["side"] = np.zeros(npair, np.int8)
    done = 0
    with processes(max(1, min(n_cores, len(chunks))), initializer=_init, initargs=(shared,)) as ex:
        for f in as_completed([ex.submit(_chunk, c) for c in chunks]):
            idx, res = f.result()
            for q, r in zip(idx, res):
                for k in out:
                    out[k][q] = r[k]
            done += len(idx)
            if done == have.size or done % max(size, have.size // 10) < len(idx):
                log("  pairs measured: %d / %d" % (done, have.size))
    return out
