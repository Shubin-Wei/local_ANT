"""Compiled inner loops of the cc step: the linear detrend and quality statistics of segments, the pair products of the
segment spectra of one time bin (pair_sums) and the robust stack of a pair's sub-stacks (huber_stack_chunk).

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
GEMM_BLOCK_BYTES = 64 * 1024**2  # limit temporary matrices per thread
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


def _gemm_block(spec, good, iu, ju, f0, f1, acc):
    s = np.where(good[:, :, None], spec[:, :, f0:f1], 0)
    A = np.ascontiguousarray(s.transpose(2, 1, 0), dtype=np.complex128)  # [freq, station, segment]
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
    # A batched Gram matrix uses all station pairs, including unrequested ones.
    # Include the extracted pairs and the masked, converted and conjugate spectra.
    bytes_per_freq = 16 * (nsta**2 + npair + 3 * nsta * nk)
    if nsta >= 16 and npair >= GEMM_MIN_FRACTION * nsta * (nsta - 1) / 2 and bytes_per_freq <= GEMM_BLOCK_BYTES:
        g = good[:nk].astype(np.int32)
        count += (g.T @ g)[iu, ju]
        block = min(GEMM_FREQ_BLOCK, GEMM_BLOCK_BYTES // bytes_per_freq)
        edges = np.r_[np.arange(0, nb, block), nb]
        fn, jobs = _gemm_block, [(spec[:nk], good[:nk], iu, ju, f0, f1, acc) for f0, f1 in zip(edges[:-1], edges[1:])]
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


@njit(cache=True, nogil=True)
def segment_metrics(x, ok, starts, n):
    """Gap status, absolute peak and RMS after removing the line from each window."""
    gapfree = np.zeros(starts.size, np.bool_)
    peak = np.zeros(starts.size, np.float64)
    rms = np.zeros(starts.size, np.float64)
    for k, s0 in enumerate(starts):
        if not ok[s0 : s0 + n].all():
            continue
        gapfree[k] = True
        residual = detrend_linear(np.ascontiguousarray(x[s0 : s0 + n]).reshape(1, n))[0]
        ss, largest = 0.0, 0.0
        for v in residual:
            ss += v * v
            largest = max(largest, abs(v))
        peak[k] = largest
        rms[k] = np.sqrt(ss / n)
    return gapfree, peak, rms


@njit(cache=True, nogil=True)
def _huber_stack_chunk(sub_ccf, sub_cnt, out_ccf, out_wts, p0, p1, k, n_iter):
    nsub, _, nlag = sub_ccf.shape
    B = np.empty(nlag, np.float64)
    col = np.empty(nsub, np.float64)
    r = np.empty(nsub, np.float64)
    dev = np.empty(nsub, np.float64)
    c = np.empty(nsub, np.float64)
    w = np.empty(nsub, np.float64)
    act = np.empty(nsub, np.int64)
    n_down = 0
    n_active = 0
    for q in range(p0, p1):
        nv = 0
        for s in range(nsub):
            if sub_cnt[s, q] > 0:
                act[nv] = s
                c[nv] = np.float64(sub_cnt[s, q])
                nv += 1
        if nv == 0:
            for j in range(nlag):
                out_ccf[q, j] = 0.0
            continue
        n_active += nv
        if nv < 3:
            ws = 0.0
            for a in range(nv):
                ws += c[a]
                out_wts[act[a], q] = np.float32(c[a])
            inv_w = 1.0 / max(1.0, ws)
            for j in range(nlag):
                acc = 0.0
                for a in range(nv):
                    acc += c[a] * np.float64(sub_ccf[act[a], q, j])
                out_ccf[q, j] = acc * inv_w
            continue
        for j in range(nlag):
            for a in range(nv):
                col[a] = np.float64(sub_ccf[act[a], q, j])
            B[j] = np.median(col[:nv])
        for a in range(nv):
            w[a] = c[a]
        for _ in range(n_iter):
            for a in range(nv):
                s_idx = act[a]
                ss = 0.0
                for j in range(nlag):
                    d = np.float64(sub_ccf[s_idx, q, j]) - B[j]
                    ss += d * d
                r[a] = np.sqrt(ss * c[a])
            med_r = np.median(r[:nv])
            for a in range(nv):
                dev[a] = abs(r[a] - med_r)
            mad_r = 1.4826 * np.median(dev[:nv])
            thr = med_r + k * max(mad_r, 0.25 * med_r)
            ws = 0.0
            for a in range(nv):
                if r[a] > thr:
                    sc = thr / max(r[a], 1e-30)
                    w[a] = c[a] * sc * sc
                else:
                    w[a] = c[a]
                ws += w[a]
            if ws <= 0.0:
                for a in range(nv):
                    w[a] = c[a]
                break
            inv_w = 1.0 / ws
            for j in range(nlag):
                acc = 0.0
                for a in range(nv):
                    acc += w[a] * np.float64(sub_ccf[act[a], q, j])
                B[j] = acc * inv_w
        for j in range(nlag):
            out_ccf[q, j] = B[j]
        for a in range(nv):
            out_wts[act[a], q] = np.float32(w[a])
            if w[a] < 0.999 * c[a]:
                n_down += 1
    return n_down, n_active


def huber_stack_chunk(sub_ccf, sub_cnt, out_ccf, out_wts, threads=1, k=2.0, n_iter=5):
    """Count-weighted Huber IRLS stack for a chunk of pairs -> (n_downweighted, n_active)."""
    m = sub_cnt.shape[1]
    if m == 0:
        return 0, 0
    if threads <= 1 or m < 64:
        return _huber_stack_chunk(sub_ccf, sub_cnt, out_ccf, out_wts, 0, m, float(k), int(n_iter))
    edges = np.linspace(0, m, min(m, 2 * threads) + 1).astype(np.int64)
    n_down = 0
    n_active = 0
    with ThreadPoolExecutor(threads) as ex:
        futs = [
            ex.submit(_huber_stack_chunk, sub_ccf, sub_cnt, out_ccf, out_wts, int(a), int(b), float(k), int(n_iter))
            for a, b in zip(edges[:-1], edges[1:])
            if b > a
        ]
        for fut in futs:
            d, a = fut.result()
            n_down += int(d)
            n_active += int(a)
    return n_down, n_active
