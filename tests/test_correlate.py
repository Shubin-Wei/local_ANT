"""Pair sums of the cc step."""

import numpy as np

from lant import cc_kernel as K


def test_pair_sums_add_the_cross_spectra_of_the_good_segments():
    rng = np.random.default_rng(0)
    nk, ns, nf = 8, 5, 6
    spec = (rng.normal(size=(nk, ns, nf)) + 1j * rng.normal(size=(nk, ns, nf))).astype(np.complex64)
    good = rng.random((nk, ns)) > 0.3
    iu, ju = np.triu_indices(ns, 1)
    both = (good[:, iu] & good[:, ju])[..., None]
    want = 2 * np.sum(np.where(both, np.conj(spec[:, iu]) * spec[:, ju], 0), axis=0)
    for threads in (1, 3):
        acc = np.zeros((iu.size, nf), np.complex128)
        for _ in range(2):  # two blocks of segments: added to acc
            K.pair_sums(spec, good, nk, iu, ju, acc, threads)
        assert np.allclose(acc, want, rtol=1e-6)


def test_worker_blas_threads_are_limited():
    from threadpoolctl import threadpool_info, threadpool_limits

    from lant import resources

    with threadpool_limits():  # restores the limits afterwards
        resources.limit_threads(1)
        assert all(i["num_threads"] == 1 for i in threadpool_info())


def test_detect_spectral_lines_and_zero_phase_notch():
    from lant.correlate import apply_notches, detect_spectral_lines

    fs, n = 50.0, 2001
    t = (np.arange(n) - n // 2) / fs
    rng = np.random.default_rng(7)
    # Broadband signal + strong coherent 4.5 Hz spike across 12 pairs
    sig = rng.normal(0.0, 0.2, size=(12, n)) + 0.5 * np.cos(2 * np.pi * 4.5 * t)[None, :]
    lines = detect_spectral_lines(sig, fs, 0.5, 16.0)
    assert any(abs(fc - 4.5) < 0.05 and ratio > 4.0 for fc, _, ratio in lines)
    notched = apply_notches(sig, fs, [(fc, hw) for fc, hw, _ in lines])
    # Spike removed; symmetric signal stays symmetric (zero phase shift)
    assert detect_spectral_lines(notched, fs, 0.5, 16.0) == []
    sym_pulse = np.exp(-0.5 * (t / 0.2) ** 2)[None, :]
    out = apply_notches(sym_pulse, fs, [(4.5, 0.06)])
    assert np.allclose(out[0], out[0, ::-1], atol=1e-12)
