"""Pieces of the linear system of one DSurfTomo iteration (REAL arithmetic, DSurfTomo a651faf, MIT, main.f90 lines
361-467) that lant keeps: the DWS, the sum of |G| over each parameter column, its maximum and mean (log only), and the
residual statistics after LSMR (REAL sums of the weighted residuals and their squares, and the dnrm2-based rms of the
log line).  lant's own: the Huber weights by median and MAD per period (huber_weights), in place of DSurfTomo's quartile
rejection; the regularization rows are in model_regularization.
"""

import math

import numpy as np
from numba import njit

F = np.float32

MAD_SCALE = 1.4826  # MAD x 1.4826 estimates the standard deviation of normal data (Rousseeuw & Croux 1993)
# Rows a period needs for its own median and MAD; fewer: the nearest periods are pooled with it until there are
# this many.  The MAD scale of n normal values has a standard error of about 1.16 sigma / sqrt(n) (its asymptotic
# efficiency is 37 %, Rousseeuw & Croux 1993), about 25 % at 20 rows.
MAD_MIN_ROWS = 20


def robust_centre_scale(residuals, groups=None, min_rows=MAD_MIN_ROWS):
    """Median and 1.4826 MAD of the residuals, per group (period) when groups is given -> two arrays, one value per
    residual.  A group with fewer than min_rows residuals takes the nearest groups (in group order) as well."""
    r = np.asarray(residuals, np.float64)
    if groups is None:
        med = np.median(r) if r.size else 0.0
        return np.full(r.size, med), np.full(r.size, MAD_SCALE * np.median(np.abs(r - med)) if r.size else 0.0)
    g = np.asarray(groups)
    keys, inverse, counts = np.unique(g, return_inverse=True, return_counts=True)
    centre, scale = np.zeros(r.size), np.zeros(r.size)
    for i in range(len(keys)):
        lo = hi = i
        while counts[lo : hi + 1].sum() < min_rows and (lo > 0 or hi < len(keys) - 1):
            # widen towards the side whose next group is nearer in group order; on a tie both
            below = keys[i] - keys[lo - 1] if lo > 0 else np.inf
            above = keys[hi + 1] - keys[i] if hi < len(keys) - 1 else np.inf
            if below <= above:
                lo -= 1
            if above <= below:
                hi += 1
        pool = r[(inverse >= lo) & (inverse <= hi)]
        med = np.median(pool)
        centre[inverse == i] = med
        scale[inverse == i] = MAD_SCALE * np.median(np.abs(pool - med))
    return centre, scale


def huber_weights(residuals, k, groups=None, min_rows=MAD_MIN_ROWS, kinds=None):
    """lant's robust weighting (replaces main.f90's rejection): a residual further than k x 1.4826 x MAD from the
    median gets the Huber weight sqrt(k x 1.4826 MAD / |r - median|) instead of weight 0 (iteratively reweighted
    least squares, Huber 1981; median absolute deviation, Rousseeuw & Croux 1993, JASA 88, 1273-1283; k = 3, 'very
    conservative', Leys et al. 2013, J. Exp. Soc. Psychol. 49, 764-766), so its pull on the model is bounded but not
    lost.  Hard rejection dropped the travel times through strong anomalies in the first iteration (23 % of them
    on a synthetic basin model), which then could no longer pull the model towards them.  Centred on the median and
    symmetric: DSurfTomo's rule (outside threshold x [q25, q75] of the signed residuals) is neither, and on a
    synthetic checkerboard with 1 % noise it dropped 12 % of the data, mostly the pattern's own signal.

    groups: the period of each residual.  The rule assumes the residuals share one distribution, but a phase error
    becomes a travel-time error proportional to the period (t = -(phi - phi0) / omega): on lant's areal synthetic
    example the robust spread rose from 7 ms at 0.21 s to 19 ms at 0.84 s, and one MAD of all periods took 77 of
    its 96 rejections from the longest third of the periods.  The median and the MAD are therefore taken per period
    (robust_centre_scale).  kinds: phase or group velocity of each residual (inv.data both); a period short of rows
    is pooled only with periods of its own kind, whose travel times have their own errors.  A group whose MAD is 0
    keeps weight 1.  -> (weights, weighted residuals)."""
    r = np.asarray(residuals, F)
    centre, scale = np.zeros(len(r)), np.zeros(len(r))
    kinds = np.zeros(len(r), bool) if kinds is None else np.asarray(kinds)
    for kind in np.unique(kinds):
        m = kinds == kind
        centre[m], scale[m] = robust_centre_scale(r[m], None if groups is None else np.asarray(groups)[m], min_rows)
    threshold = k * scale
    deviation = np.abs(r.astype(np.float64) - centre)
    out = (deviation > threshold) & (scale > 0)
    weights = np.ones(len(r), F)
    weights[out] = np.sqrt(threshold[out] / deviation[out])
    return weights, r * weights


@njit(cache=True)
def _dws(cols, values, n):
    norm = np.zeros(n, np.float32)
    for i in range(values.size):
        norm[cols[i]] = norm[cols[i]] + abs(values[i])
    total = np.float32(0.0)
    largest = np.float32(0.0)
    for i in range(n):
        total = total + norm[i]
        if norm[i] > largest:
            largest = norm[i]
    return largest, total / np.float32(n)


def dws(cols, values, n):
    """Maximum and average DWS (sum of |G| per column), REAL as main.f90."""
    largest, average = _dws(np.ascontiguousarray(cols, np.int64), np.ascontiguousarray(values, F), n)
    return F(largest), F(average)


@njit(cache=True)
def _column_sums(cols, values, n):
    norm = np.zeros(n, np.float32)
    for i in range(values.size):
        norm[cols[i]] = norm[cols[i]] + abs(values[i])
    return norm


def dws_nodes(cols, values, n):
    """DWS of every column (sum of |G|, REAL, as _dws), for lant: > 0 where a column of the Jacobian has data after
    the rejection."""
    return _column_sums(np.ascontiguousarray(cols, np.int64), np.ascontiguousarray(values, F), n)


@njit(cache=True)
def dnrm2(x):
    """Reference-BLAS dnrm2 in REAL (DSurfTomo's lsmrblas.f90), for the rms of the log line."""
    n = x.size
    if n < 1:
        return F(0.0)
    if n == 1:
        return abs(x[0])
    scale = F(0.0)
    ssq = F(1.0)
    for i in range(n):
        if x[i] != F(0.0):
            absxi = abs(x[i])
            if scale < absxi:
                t = scale / absxi
                ssq = F(1.0) + ssq * (t * t)
                scale = absxi
            else:
                t = absxi / scale
                ssq = ssq + t * t
    return scale * F(math.sqrt(ssq))


@njit(cache=True)
def _sums(r):
    s = np.float32(0.0)
    s2 = np.float32(0.0)
    for i in range(r.size):
        s = s + r[i]
        s2 = s2 + r[i] * r[i]
    return s, s2


def residual_statistics(residuals):
    """mean, std_devs and rms of main.f90's log line (REAL; std is NaN if the variance rounds below 0)."""
    r = np.ascontiguousarray(residuals, F)
    n = F(len(r))
    s, s2 = _sums(r)
    mean = F(s) / n
    variance = F(s2) / n - mean * mean
    std = F(math.sqrt(variance)) if variance >= 0 else F(np.nan)
    rms = F(dnrm2(r)) / F(math.sqrt(n))
    return mean, std, rms
