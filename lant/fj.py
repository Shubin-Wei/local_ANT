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
from scipy.special import j0


def spectrum_at(x, lag, f):
    """Real part of the spectrum of the two-sided correlations x [npair, nlag] (lag in s, centred on 0) at the
    frequencies f: the cosine transform (the sine part is the antisymmetric part, not used)."""
    return x.astype(np.float64) @ np.cos(2 * np.pi * np.outer(lag, f))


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


def stack_spectra(path, rows, freqs, block=2000):
    """spectrum_at of the stacked correlations of the pairs rows (increasing) of stack.h5 -> [len(rows), nfreq],
    read a block of pairs at a time (the stack of a large array need not fit in memory)."""
    import h5py

    with h5py.File(path, "r") as h:
        L = (h["ccf"].shape[1] - 1) // 2
        lag = np.arange(-L, L + 1) / float(h.attrs["fs"])
        X = np.empty((len(rows), len(freqs)))
        for i0 in range(0, len(rows), block):
            X[i0 : i0 + block] = spectrum_at(h["ccf"][rows[i0 : i0 + block]], lag, freqs)
    return X


def image(X, dist, freqs, c, log=None):
    """max(I(f, c), 0) [nfreq, nc] of the spectra X [npair, nfreq] (stack_spectra, spectrum_at) of the pairs at
    distances dist (km): the positive main lobes, as Wang et al. (2019) and CC-FJpy (Li et al. 2021) (|I| would
    turn the negative side lobes of J0 into false ridges); log: a line per tenth of the frequencies."""
    out = np.zeros((len(freqs), len(c)))
    every = max(1, len(freqs) // 10)
    for i, f in enumerate(freqs):
        out[i] = np.maximum(fj_integral(X[:, i], dist, 2 * np.pi * f / c), 0.0)
        if log and ((i + 1) % every == 0 or i + 1 == len(freqs)):
            log("  F-J spectrum: %d / %d frequencies" % (i + 1, len(freqs)))
    return out


def pick(img, c, freqs, band=None):
    """Largest value of each frequency inside `band` (Hz; None: every frequency); a peak on the edge of the
    velocity scan is not a ridge and is not picked.  -> picks (NaN where none)."""
    out = np.full(len(freqs), np.nan)
    for i, f in enumerate(freqs):
        if band is not None and not (band[0] * (1 - 1e-9) <= f <= band[1] * (1 + 1e-9)):
            continue
        j = int(np.argmax(img[i]))
        if 0 < j < len(c) - 1 and img[i, j] > 0:
            out[i] = c[j]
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
    for x, j in enumerate(picked):
        f = freqs[order[x]]
        if 0 < j < len(c) - 1 and (band is None or band[0] * (1 - 1e-9) <= f <= band[1] * (1 + 1e-9)):
            out[order[x]] = c[j]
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
