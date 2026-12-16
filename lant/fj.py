"""Array phase-velocity spectrum by the frequency-Bessel (F-J) transform (Wang, Wu & Chen 2019).

For a laterally uniform medium and isotropic noise the cross-correlation spectrum of two stations r apart is
C(r, w) ~ J0(w r / c(w)) (Aki 1957).  The F-J spectrum

    I(w, c) = integral C(r, w) J0(w r / c) r dr

is largest where c is the phase velocity of a mode at w.  As in the open-source CC-FJpy (Li et al. 2021) for noise
data, C is the real part of the spectrum of the stacked correlation, and the integral over the pairs is the
trapezoidal rule over the distances in increasing order, the pairs at one distance averaged; double precision.
Every pair with data is used.
"""

import numpy as np
from scipy.signal import find_peaks
from scipy.special import j0, y0

from .signal import branches, refine_peak, runs_of


def spectrum_at(x, lag, f):
    """Real part of the spectrum of the two-sided correlations x [npair, nlag] (lag in s, centred on 0) at the
    frequencies f: the cosine transform (the sine part is the antisymmetric part, not used)."""
    return x.astype(np.float64) @ np.cos(2 * np.pi * np.outer(lag, f))


def causal_spectra_at(x, fs, maxlag, f):
    """Complex one-sided (causal symmetric) cosine + i sine spectrum of two-sided correlations x [npair, 2L+1] at
    frequencies f, for the Modified F-J transform (Xi et al. 2021; CC-FJpy).  The t = 0 sample is weighted by 0.5 so
    that its real part matches spectrum_at."""
    pos, neg = branches(np.asarray(x, np.float64), fs, maxlag)
    sym = 0.5 * (pos + neg)
    t = np.arange(sym.shape[1]) / fs
    w0 = np.ones_like(t)
    w0[0] = 0.5
    sw = sym * w0[None, :]
    c_cos = 2.0 * (sw @ np.cos(2 * np.pi * np.outer(t, f)))
    c_sin = 2.0 * (sw @ np.sin(2 * np.pi * np.outer(t, f)))
    return (c_cos + 1j * c_sin).astype(np.complex128)


def fj_integral(X, r, k):
    """I(k) = sum over the distances of X J0(k r) r dr with the trapezoidal weights of the sorted distances r; pairs
    at the same distance (to 1 mm; a regular array has many) are averaged first: the trapezoidal rule needs distinct
    abscissas, and between equal ones it gives the pairs in the middle no weight, whichever they are."""
    r, inv = np.unique(np.round(np.asarray(r, np.float64), 6), return_inverse=True)
    X = np.bincount(inv, np.asarray(X, np.float64), len(r)) / np.bincount(inv, minlength=len(r))
    w = np.empty(len(r))
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    w[0], w[-1] = 0.5 * (r[1] - r[0]), 0.5 * (r[-1] - r[-2])
    a = X * r * w
    out = np.zeros(len(k))
    for i0 in range(0, len(r), 2000):  # blocks of pairs: bounded memory
        out += a[i0 : i0 + 2000] @ j0(np.outer(r[i0 : i0 + 2000], k))
    return out


def mfj_integral(X_cos, X_sin, r, k):
    """Modified F-J integral (Xi et al. 2021): Re[integral conj(X_+(r, w)) H0^(1)(k r) r dr] =
    integral (X_cos J0(k r) + X_sin Y0(k r)) r dr with trapezoidal weights after averaging equal distances.
    Pairs with r <= 0 are excluded because Y0(0) = -inf."""
    r = np.asarray(r, np.float64)
    X_cos = np.asarray(X_cos, np.float64)
    X_sin = np.asarray(X_sin, np.float64)
    valid = r > 0
    if not np.all(valid):
        r, X_cos, X_sin = r[valid], X_cos[valid], X_sin[valid]
    if len(r) < 2:
        return np.zeros(len(k))
    r, inv = np.unique(np.round(r, 6), return_inverse=True)
    if len(r) < 2:
        return np.zeros(len(k))
    cnt = np.bincount(inv, minlength=len(r))
    Xc = np.bincount(inv, X_cos, len(r)) / cnt
    Xs = np.bincount(inv, X_sin, len(r)) / cnt
    w = np.empty(len(r))
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    w[0], w[-1] = 0.5 * (r[1] - r[0]), 0.5 * (r[-1] - r[-2])
    ac = Xc * r * w
    as_ = Xs * r * w
    out = np.zeros(len(k))
    for i0 in range(0, len(r), 2000):
        kr = np.outer(r[i0 : i0 + 2000], k)
        out += ac[i0 : i0 + 2000] @ j0(kr) + as_[i0 : i0 + 2000] @ y0(kr)
    return out


def stack_spectra(path, rows, freqs, block=2000, analytic=False):
    """spectrum_at (or causal_spectra_at when analytic=True for Modified F-J) of the stacked correlations of the pairs
    rows (increasing) of stack.h5 -> [len(rows), nfreq], read a block of pairs at a time."""
    import h5py

    with h5py.File(path, "r") as h:
        L = (h["ccf"].shape[1] - 1) // 2
        fs = float(h.attrs["fs"])
        if analytic:
            maxlag = float(h.attrs.get("maxlag", L / fs))
            X = np.empty((len(rows), len(freqs)), np.complex128)
            for i0 in range(0, len(rows), block):
                X[i0 : i0 + block] = causal_spectra_at(h["ccf"][rows[i0 : i0 + block]], fs, maxlag, freqs)
        else:
            lag = np.arange(-L, L + 1) / fs
            X = np.empty((len(rows), len(freqs)), np.float64)
            for i0 in range(0, len(rows), block):
                X[i0 : i0 + block] = spectrum_at(h["ccf"][rows[i0 : i0 + block]], lag, freqs)
    return X


def image(X, dist, freqs, c, log=None):
    """max(I(f, c), 0) [nfreq, nc] of the spectra X [npair, nfreq] (stack_spectra, spectrum_at, or causal_spectra_at
    for Modified F-J when X is complex) of the pairs at distances dist (km): the positive main lobes, as Wang et al.
    (2019), Xi et al. (2021) and CC-FJpy (Li et al. 2021); log: a line per tenth of the frequencies."""
    out = np.zeros((len(freqs), len(c)))
    every = max(1, len(freqs) // 10)
    is_mfj = np.iscomplexobj(X)
    for i, f in enumerate(freqs):
        k = 2 * np.pi * f / c
        val = mfj_integral(np.real(X[:, i]), np.imag(X[:, i]), dist, k) if is_mfj else fj_integral(X[:, i], dist, k)
        out[i] = np.maximum(val, 0.0)
        if log and ((i + 1) % every == 0 or i + 1 == len(freqs)):
            log("  F-J spectrum: %d / %d frequencies" % (i + 1, len(freqs)))
    return out


def pick(img, c, freqs, band=None):
    """Largest value of each frequency inside `band` (Hz; None: every frequency) with parabolic sub-grid refinement;
    a peak on the edge of the velocity scan is not a ridge and is not picked.  -> picks (NaN where none)."""
    out = np.full(len(freqs), np.nan)
    c_idx = np.arange(len(c))
    for i, f in enumerate(freqs):
        if band is not None and not (band[0] * (1 - 1e-9) <= f <= band[1] * (1 + 1e-9)):
            continue
        j = int(np.argmax(img[i]))
        if 0 < j < len(c) - 1 and img[i, j] > 0:
            j_ref = refine_peak(img[i], j)
            out[i] = float(np.interp(j_ref, c_idx, c))
    return out


def ridge(img, c, freqs, band, weight):
    """Maximise sum of normalised peak heights minus weight * sum of squared speed steps (km/s).

    The amplitude and continuity objective follows pysismo.pscrosscorr.dispcurve_penaltyfunc.
    Here dynamic programming searches all paths through positive interior F-J peaks. A missing
    row breaks the path, so it supplies neither a pick nor a constraint across the gap.
    """
    candidates = []
    for f, row in zip(freqs, img):
        if band is not None and not (band[0] * (1 - 1e-9) <= f <= band[1] * (1 + 1e-9)):
            candidates.append([])
            continue
        peaks = find_peaks(row)[0]
        candidates.append(peaks[row[peaks] > 0])

    out = np.full(len(freqs), np.nan)
    grid = np.arange(len(c))
    for start, end in runs_of([len(j) > 0 for j in candidates]):
        back = []
        previous = None
        for i in range(start, end):
            j = candidates[i]
            amplitude = img[i, j]
            score = amplitude / amplitude.max()
            if previous is not None:
                jumps = c[j, None] - c[candidates[i - 1]]
                paths = previous - weight * jumps**2
                back.append(np.argmax(paths, axis=1))
                score += paths[np.arange(len(j)), back[-1]]
            previous = score
        best = int(np.argmax(previous))
        for i in range(end - 1, start - 1, -1):
            j = candidates[i][best]
            out[i] = np.interp(refine_peak(img[i], j), grid, c)
            if i > start:
                best = back.pop()[best]
    return out


def climb(column, j, step=3):
    """EGFAnalysisTimeFreq's search at one period (AutoSearch, EGFAnalysisTimeFreq.m:3443-3524): walk from sample j
    in steps of `step` samples while the image increases, on each side, and take the largest value of the walked
    range."""
    lo = hi = j
    while True:
        new = max(0, lo - step)
        moved = column[lo] < column[new]
        lo = new
        if not moved:
            break
    while True:
        new = min(hi + step, column.size - 1)
        moved = column[hi] < column[new]
        hi = new
        if not moved:
            break
    return lo + int(np.argmax(column[lo : hi + 1]))


def trace(img, c, freqs, points, band=None):
    """The ridge through guide points [(f, c), ...] read from the F-J figure, as EGFAnalysisTimeFreq
    (Yao et al. 2006) picks a curve through clicked points (AutoSearchMultiplePoints): from the point of the
    longest period the ridge is followed to longer periods, then to shorter periods, each period starting from
    the pick of the previous one or, at a guide point, from that point.  Outside `band` and on the edge of the
    velocity scan: NaN."""
    order = np.argsort(-freqs)  # by increasing period, as in EGFAnalysisTimeFreq
    col = {int(np.argmin(np.abs(np.log(freqs[order] / f)))): int(np.argmin(np.abs(c - v))) for f, v in points}
    xs = sorted(col)
    picked = np.zeros(len(freqs), int)
    j = col[xs[-1]]
    for x in range(xs[-1], len(freqs)):
        j = picked[x] = climb(img[order[x]], j)
    j = picked[xs[-1]]
    for x in range(xs[-1], -1, -1):
        j = picked[x] = climb(img[order[x]], col.get(x, j) if x != xs[-1] else j)
    out = np.full(len(freqs), np.nan)
    c_idx = np.arange(len(c))
    for x, j in enumerate(picked):
        f = freqs[order[x]]
        if (
            0 < j < len(c) - 1
            and img[order[x], j] > 0
            and (band is None or band[0] * (1 - 1e-9) <= f <= band[1] * (1 + 1e-9))
        ):
            j_ref = refine_peak(img[order[x]], j)
            out[order[x]] = float(np.interp(j_ref, c_idx, c))
    return out


# the farthest of the nearest points has tricube weight 0: 7 points leave 6 with weight, so that a robust refit can
# weigh an outlier down (with 3, as span 0.3 gives on a band of up to 13 frequencies, a fit interpolates them exactly)
MIN_NEAR = 7


def rlowess(x, y, span=0.3, robust=5):
    """Robust locally weighted linear regression (lowess, Cleveland 1979), as MATLAB's smooth(x, y, span, 'rlowess'):
    each value is a straight line fitted by weighted least squares to its nearest ceil(span n) points, at least MIN_NEAR, with tricube
    weights of the distance; then `robust` refits with bisquare weights of the residuals (zero beyond 6 median
    absolute residuals), which takes isolated outliers out."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    k = min(n, max(MIN_NEAR, int(np.ceil(span * n))))
    near = np.argsort(np.abs(x[:, None] - x[None, :]), axis=1, kind="stable")[:, :k]
    rw = np.ones(n)
    out = np.empty(n)
    for it in range(robust + 1):
        for i in range(n):
            j = near[i]
            d = np.abs(x[j] - x[i])
            w = (1 - (d / d.max()) ** 3) ** 3 * rw[j] if d.max() > 0 else rw[j]
            sw = np.sqrt(w)
            A = np.vander(x[j] - x[i], 2) * sw[:, None]
            out[i] = np.linalg.lstsq(A, y[j] * sw, rcond=None)[0][-1]
        r = y - out
        mad = np.median(np.abs(r))
        if mad == 0:
            break
        u = r / (6 * mad)
        rw = np.where(np.abs(u) < 1, (1 - u**2) ** 2, 0.0)
    return out


def smooth_curve(freqs, picks, span=0.3):
    """The reference from the picks, as GSpecDisp makes its average dispersion curve (Sadeghisorkhani et al. 2018):
    the picks smoothed against period with robust local regression, span 0.3 (GSpecDisp uses the local quadratic,
    rloess; lant the local line, rlowess: on a short band a quadratic bends to an outlier at its end); frequencies between picks interpolated (ln f); NaN
    outside the range of the picks (no extrapolation)."""
    ok = np.isfinite(picks)
    if ok.sum() < 3:
        raise RuntimeError("the F-J spectrum gave %d picks; at least 3 are needed for a reference curve" % ok.sum())
    f = freqs[ok]
    s = rlowess(1 / f, picks[ok], span)
    o = np.argsort(f)
    out = np.interp(np.log(freqs), np.log(f[o]), s[o])
    out[(freqs < f.min() * (1 - 1e-9)) | (freqs > f.max() * (1 + 1e-9))] = np.nan
    return out
