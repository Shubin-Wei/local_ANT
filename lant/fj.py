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
    if len(r) < 2:
        return np.zeros(len(k))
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
    # Distance rounding is part of the quadrature; exclude points rounded to
    # zero before evaluating the singular Y0 kernel.
    valid = np.round(r, 6) > 0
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
    for start, end in runs_of([len(j) > 0 for j in candidates]):
        rows = np.arange(start, end)
        out[rows] = _ridge_path(img, c, rows, candidates[start:end], weight)
    return out


def _ridge_path(img, c, rows, candidates, weight, log_spacing=None):
    """Dynamic programming over the candidate peaks, then parabolic refinement of the selected ridge."""
    velocity = c if log_spacing is None else np.log(c)
    back = []
    previous = None
    for k, (i, j) in enumerate(zip(rows, candidates)):
        amplitude = img[i, j]
        if log_spacing is None:
            score = amplitude / amplitude.max()
        else:
            score = np.sqrt(amplitude / img[i].max())
        if previous is not None:
            jumps = velocity[j, None] - velocity[candidates[k - 1]]
            spacing = 1.0 if log_spacing is None else log_spacing[k - 1]
            paths = previous - (weight / spacing) * jumps**2
            back.append(np.argmax(paths, axis=1))
            score += paths[np.arange(len(j)), back[-1]]
        previous = score
    best = int(np.argmax(previous))
    out = np.empty(len(rows))
    grid = np.arange(len(c))
    for k in range(len(rows) - 1, -1, -1):
        j = candidates[k][best]
        out[k] = np.interp(refine_peak(img[rows[k]], j), grid, c)
        if k:
            best = back.pop()[best]
    return out


def trace(img, c, freqs, points, band=None):
    """Find one F-J ridge constrained by all guide points simultaneously.

    Each guide fixes the nearest positive interior peak in the nearest row with peaks. The score rewards
    the square root of the relative peak height and penalizes the integrated squared slope
    in log frequency and log velocity. Rows without peaks supply no pick or amplitude score.
    """
    log_freqs = np.log(freqs)
    rows, candidates = [], []
    for i in np.argsort(freqs):
        peaks = find_peaks(img[i])[0]
        peaks = peaks[img[i, peaks] > 0]
        if not len(peaks):
            continue
        rows.append(i)
        candidates.append(peaks)
    out = np.full(len(freqs), np.nan)
    if rows:
        log_rows = log_freqs[rows]
        guides = {int(np.argmin(np.abs(log_rows - np.log(f)))): v for f, v in points}
        for k, v in guides.items():
            peaks = candidates[k]
            candidates[k] = peaks[[np.argmin(np.abs(c[peaks] - v))]]
        out[rows] = _ridge_path(img, c, rows, candidates, weight=10.0, log_spacing=np.diff(log_rows))
    if band is not None:
        out[(freqs < band[0] * (1 - 1e-9)) | (freqs > band[1] * (1 + 1e-9))] = np.nan
    return out


# the farthest of the nearest points has tricube weight 0: 7 points leave 6 with weight, so that a robust refit can
# weigh an outlier down (with 3, as span 0.3 gives on a band of up to 13 frequencies, a fit interpolates them exactly)
MIN_NEAR = 7


def rlowess(x, y, span=0.3, robust=5):
    """Robust locally weighted linear regression (lowess, Cleveland 1979), as MATLAB's smooth(x, y, span, 'rlowess'):
    each value is a straight line fitted by weighted least squares to its nearest ceil(span n) points, at least MIN_NEAR, with tricube
    weights of the distance; then `robust` refits with bisquare weights of the residuals (zero beyond 6 median
    absolute residuals), which takes isolated outliers out.  As Cleveland's lowest (the lowess of R): a value whose
    neighbours all weigh nothing keeps its own, and where the weighted neighbours are too close in x for a line
    (spread below 0.001 of the range of x) their weighted mean is taken.  The median residual is that of all values,
    so a robust refit can weigh every neighbour of a scattered end of an otherwise smooth curve down to zero."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    k = min(n, max(MIN_NEAR, int(np.ceil(span * n))))
    near = np.argsort(np.abs(x[:, None] - x[None, :]), axis=1, kind="stable")[:, :k]
    tiny = 1e-3 * (x.max() - x.min())
    rw = np.ones(n)
    out = np.empty(n)
    for it in range(robust + 1):
        for i in range(n):
            j = near[i]
            d = np.abs(x[j] - x[i])
            w = (1 - (d / d.max()) ** 3) ** 3 * rw[j] if d.max() > 0 else rw[j]
            if w.sum() <= 0:
                out[i] = y[i]
                continue
            w = w / w.sum()
            dx = x[j] - x[i]
            mean = np.sum(w * dx)
            spread = np.sum(w * (dx - mean) ** 2)
            fit = np.sum(w * y[j])  # the weighted mean, or the line at x[i] below
            if np.sqrt(spread) > tiny:
                fit += np.sum(w * (dx - mean) * y[j]) / spread * (0.0 - mean)
            out[i] = fit
        r = y - out
        mad = np.median(np.abs(r))
        if 6 * mad < 1e-7 * np.mean(np.abs(y)):  # a fit to rounding error (lowest of R): no outlier to weigh down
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
