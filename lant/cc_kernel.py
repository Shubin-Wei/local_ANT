"""Compiled inner loops of the cc step: the linear detrend of a segment (detrend_linear) and the pair products of
the segment spectra of one time bin (pair_sums).

For every pair p = (iu[p], ju[p]) and frequency f:  acc[p, f] += sum over the segments k of
conj(F[k, i, f]) * F[k, j, f], added in double precision.  When the pairs are most of all the pairs of the stations
(the usual case), the products of a block of frequencies are one complex matrix product per frequency,
spec^H @ spec, spread over threads (the batched products of FastXC and CC-FJpy); a sparse pair set
(cc.max_distance_km) takes a compiled loop over its pairs, a block of frequencies at a time so that the spectra stay
in the cache.  Both release the interpreter lock.
"""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from numba import njit

FREQ_BLOCK = 16  # frequencies per block of the pair loop: segments x stations x 16 x 8 bytes stay in cache
GEMM_FREQ_BLOCK = 32  # frequencies per block of the matrix products
GEMM_MIN_FRACTION = 0.15  # matrix products when the pairs are at least this fraction of all pairs (and >= 16 stations)


@njit(cache=True, nogil=True)
def _pair_sums(spec, good, nk, iu, ju, p0, p1, acc, count):
    nb = spec.shape[2]
    for f0 in range(0, nb, FREQ_BLOCK):
        f1 = min(nb, f0 + FREQ_BLOCK)
        for p in range(p0, p1):
            i = iu[p]
            j = ju[p]
            for k in range(nk):
                if good[k, i] and good[k, j]:
                    if f0 == 0:  # count each joint window once, independent of the frequency blocking
                        count[p] += 1
                    for f in range(f0, f1):
                        acc[p, f] += np.complex128(np.conj(spec[k, i, f]) * spec[k, j, f])


def _gemm_block(s, iu, ju, f0, f1, acc):
    A = np.ascontiguousarray(s[:, :, f0:f1].transpose(2, 1, 0), dtype=np.complex128)  # [freq, station, segment]
    acc[:, f0:f1] += np.matmul(A.conj(), A.transpose(0, 2, 1))[:, iu, ju].T


def pair_sums(spec, good, nk, iu, ju, acc, threads=1, count=None):
    """acc[p] += sum_k<nk conj(spec[k, iu[p]]) * spec[k, ju[p]] where good[k] holds both stations.
    spec complex64 [K, nsta, nfreq], good bool [K, nsta], acc complex128 [npair, nfreq] (added to).
    If supplied, count [npair] accumulates the number of joint windows without a K x npair mask."""
    if count is None:
        count = np.zeros(iu.size, np.int32)
    npair, nsta, nb = iu.size, spec.shape[1], spec.shape[2]
    if npair == 0 or nk == 0:
        return acc
    iu = np.ascontiguousarray(iu, np.int64)
    ju = np.ascontiguousarray(ju, np.int64)
    if nsta >= 16 and npair >= GEMM_MIN_FRACTION * nsta * (nsta - 1) / 2:
        g = good[:nk].astype(np.int32)
        count += (g.T @ g)[iu, ju]
        s = np.where(good[:nk, :, None], spec[:nk], 0)  # windows not used are zero: they add nothing
        edges = np.r_[np.arange(0, nb, GEMM_FREQ_BLOCK), nb]
        fn, jobs = _gemm_block, [(s, iu, ju, f0, f1, acc) for f0, f1 in zip(edges[:-1], edges[1:])]
    else:
        edges = np.linspace(0, npair, min(npair, 4 * threads) + 1, dtype=np.int64)  # more pieces than threads
        fn, jobs = _pair_sums, [(spec, good, nk, iu, ju, a, b, acc, count) for a, b in zip(edges[:-1], edges[1:])]
    if threads <= 1 or len(jobs) == 1:
        for j in jobs:
            fn(*j)
        return acc
    with ThreadPoolExecutor(threads) as ex:
        for f in [ex.submit(fn, *j) for j in jobs]:
            f.result()
    return acc


@njit(cache=True, nogil=True)
def detrend_linear(X):
    """Subtract the least-squares line from each row in float64, releasing the GIL."""
    ns, n = X.shape
    middle = (n - 1) / 2.0
    # Centering the sample indices makes the constant and linear terms orthogonal.
    index_ss = n * (float(n) ** 2 - 1) / 12.0
    out = np.empty((ns, n), np.float64)
    for i in range(ns):
        first = np.float64(X[i, 0])
        total, moment = 0.0, 0.0
        for k in range(n):
            y = np.float64(X[i, k]) - first
            total += y
            moment += (k - middle) * y
        mean = total / n
        slope = moment / index_ss
        for k in range(n):
            out[i, k] = (np.float64(X[i, k]) - first) - (mean + slope * (k - middle))
    return out
