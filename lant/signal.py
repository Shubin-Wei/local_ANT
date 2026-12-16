"""Narrow-band filtering and helpers shared by the reference curve, the dispersion measurement and the figures."""

import numpy as np


def grid_freqs(fmin, fmax, every=1):
    """Frequencies of the 1-2-5 rule between fmin and fmax (inclusive): in each segment [a, b) of the 1-2-5 sequence
    (1-2, 2-5, 5-10 x 10^k Hz) steps of every x a / 10 from a: every = 1 gives 1.0, 1.1, ... 1.9, 2.0, 2.2, ... 4.8,
    5.0, 5.5, ... 9.5, 10, 11, ... (35 per decade, neighbours 4-10 % apart: about the constant relative spacing of
    the log-spaced grids of AFTAN and EGFAnalysisTimeFreq, in round numbers); every = 5 gives 1, 1.5, 2, 3, 4, 5, 7.5,
    10, ... (7 per decade)."""
    out = []
    for k in range(int(np.floor(np.log10(fmin))), int(np.floor(np.log10(fmax))) + 1):
        for a, b in ((1, 2), (2, 5), (5, 10)):
            lo, step = a * 10.0**k, every * a * 10.0**k / 10
            out += [lo + i * step for i in range(int(np.ceil((b - a) * 10.0**k / step - 1e-9)))]
    f = np.array([float("%.6g" % v) for v in out])
    return f[(f >= fmin * (1 - 1e-9)) & (f <= fmax * (1 + 1e-9))]


def on_grid(freqs, every):
    """Which of freqs are on the 1-2-5 grid of step every (relative tolerance 1e-4: frequencies from periods written
    to 6 decimals, e.g. 1 / 0.333333 Hz, are 1e-6 off; neighbouring grid frequencies are 4 % or more apart)."""
    freqs = np.asarray(freqs, float)
    g = grid_freqs(freqs.min() * (1 - 1e-4), freqs.max() * (1 + 1e-4), every)
    return np.abs(freqs[:, None] / g[None, :] - 1).min(axis=1) < 1e-4


def grid_step(f):
    """Step of the 1-2-5 grid (every = 1) at f: a tenth of the lower edge of its segment."""
    e = 10.0 ** np.floor(np.log10(f) + 1e-9)
    m = f / e
    return e * np.where(m >= 5 - 1e-9, 5.0, np.where(m >= 2 - 1e-9, 2.0, 1.0)) / 10


def branches(ccf, fs, maxlag):
    """Split two-sided CCFs [npair, 2L+1] into causal / acausal (time reversed) branches."""
    L = int(round(maxlag * fs))
    pos = ccf[:, L:]
    neg = ccf[:, : L + 1][:, ::-1]
    return pos, neg


def taper_samples(nt, fs, taper_s=1.0):
    """Samples of the cosine taper at the end of a branch of nt samples: taper_s, at most half of a short branch
    (maxlag below 2 taper_s)."""
    return max(1, min(nt // 2, int(taper_s * fs)))


def analytic_bank(x, fs, freqs, alpha, taper_s=1.0):
    """Narrow-band analytic signals with a Gaussian filter of constant relative width.

    x      [npair, nt] one-sided branch (t = 0 .. maxlag)
    alpha  scalar, [npair], [nfreq] (when npair == 1 or len(alpha) != npair), or [npair, nfreq]:
           H = exp(-alpha ((f - fc) / fc)^2)
    return complex128 [npair, nfreq, nt]
    """
    npair, nt = x.shape
    nf = len(freqs)
    w = np.ones(nt)
    ntap = taper_samples(nt, fs, taper_s)
    w[-ntap:] = 0.5 + 0.5 * np.cos(np.pi * np.arange(ntap) / ntap)
    nfft = int(2 ** np.ceil(np.log2(max(4 * nt, 4096))))
    X = np.fft.fft(x * w, n=nfft, axis=1)
    f = np.fft.fftfreq(nfft, 1 / fs)
    pos = f > 0
    alpha_arr = np.asarray(alpha, float)
    if alpha_arr.ndim == 0:
        alpha_2d = np.broadcast_to(alpha_arr, (npair, nf))
    elif alpha_arr.ndim == 1:
        if len(alpha_arr) == nf and npair == 1:
            alpha_2d = alpha_arr.reshape(1, nf)
        elif len(alpha_arr) == npair:
            alpha_2d = np.broadcast_to(alpha_arr.reshape(npair, 1), (npair, nf))
        elif len(alpha_arr) == nf:
            alpha_2d = np.broadcast_to(alpha_arr.reshape(1, nf), (npair, nf))
        else:
            raise ValueError(f"alpha length {len(alpha_arr)} does not match npair={npair} or nfreq={nf}")
    elif alpha_arr.ndim == 2:
        alpha_2d = np.broadcast_to(alpha_arr, (npair, nf))
    else:
        raise ValueError(f"alpha must be scalar, 1-D, or 2-D, got {alpha_arr.ndim}-D")
    out = np.empty((npair, nf, nt), np.complex128)
    for k, fc in enumerate(freqs):
        H = np.zeros((npair, nfft))
        H[:, pos] = 2.0 * np.exp(-alpha_2d[:, k : k + 1] * ((f[pos] - fc) / fc) ** 2)
        out[:, k] = np.fft.ifft(X * H, axis=1)[:, :nt]
    return out


def sample_at_times(a, fs, times):
    """Linear interpolation of a [..., nt] at fractional sample times [..., m]."""
    nt = a.shape[-1]
    pos = np.clip(times * fs, 0, nt - 1.000001)
    i0 = np.floor(pos).astype(int)
    fr = pos - i0
    lo = np.take_along_axis(a, i0, axis=-1)
    hi = np.take_along_axis(a, i0 + 1, axis=-1)
    return lo * (1 - fr) + hi * fr


def refine_peak(profile, idx):
    """Parabolic sub-grid refinement of a peak; returns a fractional index."""
    if idx <= 0 or idx >= len(profile) - 1:
        return float(idx)
    y0, y1, y2 = profile[idx - 1], profile[idx], profile[idx + 1]
    den = y0 - 2 * y1 + y2
    if den >= 0:
        return float(idx)
    return idx + 0.5 * (y0 - y2) / den


def runs_of(mask):
    """Contiguous runs [(start, stop), ...] of True values."""
    out = []
    k = 0
    while k < len(mask):
        if mask[k]:
            j = k
            while j < len(mask) and mask[j]:
                j += 1
            out.append((k, j))
            k = j
        else:
            k += 1
    return out


def contiguous(mask, min_run):
    """Keep only runs of at least min_run True values."""
    out = np.zeros_like(mask)
    for k, j in runs_of(mask):
        if j - k >= min_run:
            out[k:j] = True
    return out
