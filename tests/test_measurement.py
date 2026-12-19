"""The measurement against known answers.

In a laterally uniform medium with phase velocity c(f) and isotropic noise, the cross-correlation spectrum of two
stations r apart is J0(2 pi f r / c(f)) (Aki 1957): the two-station measurement and the F-J spectrum must give c(f)
back.  These are exact correlations, not data: they check that the formulas are implemented right.
"""

import numpy as np
import pytest
from scipy.special import j0

from lant import dispersion as D
from lant import fj, reference
from lant.signal import branches, grid_freqs

C_TRUE = lambda f: 2.2 + 0.9 / (1 + (np.asarray(f) / 2.0) ** 1.5)  # km/s, normal dispersion
FS, MAXLAG = 50.0, 14.0


def j0_correlations(dist, band=(0.4, 16.0), c=C_TRUE):
    L = int(MAXLAG * FS)
    nfft = 2 * L
    f = np.fft.rfftfreq(nfft, 1 / FS)
    m = (f >= band[0]) & (f <= band[1])
    tap = np.ones(m.sum())
    tap[:20] = 0.5 - 0.5 * np.cos(np.pi * np.arange(20) / 20)
    tap[-20:] = tap[:20][::-1]
    out = np.zeros((len(dist), 2 * L + 1))
    for q, d in enumerate(dist):
        S = np.zeros(len(f))
        S[m] = j0(2 * np.pi * f[m] * d / c(f[m])) * tap
        x = np.fft.irfft(S, nfft)
        out[q] = np.r_[x[-L:], x[: L + 1]]
    return out / np.abs(out).max(axis=1, keepdims=True)


def _spectra(ccf, freqs):
    L = (ccf.shape[1] - 1) // 2
    return fj.spectrum_at(ccf, np.arange(-L, L + 1) / FS, freqs)


def settings(**kw):
    p = dict(
        alpha=5.0,
        group_window=0.3,
        snr_min=5.0,
        min_wavelengths=2.0,
        group_min_wavelengths=3.0,
        reference_error=0.1,
        max_jackknife_rel=None,
        slip_cycles=0.3,
        min_points=6,
    )
    p.update(kw)
    return p


def measure(dist, ccf, freqs, c_ref, p, subsets=None):
    out = []
    for q in range(len(dist)):
        pos, neg = branches(ccf[q : q + 1], FS, MAXLAG)
        sym = 0.5 * (pos + neg)[0]
        out.append(
            D.measure_pair(
                sym,
                np.zeros((0, sym.size)) if subsets is None else subsets[q],
                dist[q],
                FS,
                freqs,
                c_ref,
                reference.group_velocity(freqs, c_ref),
                p,
            )
        )
    return out


def true_group_velocity(f):
    """U = c / (1 - (f / c) dc/df) of C_TRUE."""
    ff = np.exp(np.linspace(np.log(0.3), np.log(30.0), 20000))
    c = C_TRUE(ff)
    return np.interp(f, ff, c / (1 - ff / c * np.gradient(c, ff)))


def test_group_velocity_of_exact_correlations():
    """Envelope maximum at the instantaneous frequency (FTAN): within 1 % (95 %) of the exact group velocity; the
    median bias of the wide Gaussian filter (alpha = 5) is below 0.7 %."""
    dist = np.linspace(1.5, 11.0, 40)
    freqs = grid_freqs(1.0, 10.0)
    res = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings())
    u = np.array([r["u"] for r in res])
    ok = np.array([D.accepted(r["reason_u"], r["u"]) for r in res])
    err = u / true_group_velocity(freqs)[None, :] - 1
    assert ok.sum() > 0.5 * ok.size
    assert abs(np.median(err[ok])) < 0.007
    assert np.percentile(np.abs(err[ok]), 95) < 0.01


def test_a_group_velocity_whose_own_arrival_failed_stays_rejected():
    """The instantaneous frequency of the arrival at 2.2 Hz is 2.45 Hz, beyond 2.4 Hz, whose own arrival had too low
    an SNR: U there stays rejected (and the run's group times stay within its own frequencies)."""
    freqs = np.array([2.0, 2.2, 2.4, 2.6, 2.8])
    out = D.empty_result(5)
    out["reason"][2] = D.REASONS["snr"]
    tg = np.array([4.0, 3.8, np.nan, 3.4, 3.2])
    f_inst = np.array([2.0, 2.45, np.nan, 2.6, 2.8])
    p = settings(group_min_wavelengths=0.0, min_points=2)
    tgu = D._group(
        out, np.zeros(100), [], 6.0, FS, freqs, np.full(5, 2.0), np.full(5, 1.8), p, tg, f_inst, out["reason"] == 0
    )
    assert np.isnan(tgu[2]) and np.isnan(out["u"][2]) and out["reason_u"][2] & D.REASONS["snr"]


def test_instantaneous_frequency_up_to_nyquist():
    """Two one-sample phase steps (AFTAN's fmax): exact up to fs / 2; one step over two samples wraps above fs / 4."""
    fs = 50.0
    for f in (3.0, 15.0, 20.0, 24.0):
        an = np.exp(2j * np.pi * f * np.arange(10) / fs)
        assert abs(D.instantaneous_frequency(an, 5, fs) - f) < 1e-9


def test_filter_width_follows_the_distance_as_in_egfanalysistimefreq():
    assert np.allclose(D.alpha_of(np.array([0.0, 5.0, 100.0, 175.0, 500.0])), [5.0, 5.15, 8.0, 10.0, 20.0])


def test_analytic_bank_of_a_branch_shorter_than_its_taper():
    """A small site: maxlag 0.5 s at 100 Hz, shorter than the 1 s taper; the taper is cut to half the branch."""
    from lant.signal import analytic_bank

    t = np.arange(51) / 100.0
    an = analytic_bank(np.cos(2 * np.pi * 20 * t)[None, :], 100.0, [20.0], 5.0)
    assert an.shape == (1, 1, 51) and np.abs(an[0, 0, 10]) > 0.5


def test_group_times_follow_the_instantaneous_frequency():
    """Values at the instantaneous frequencies are moved back onto the grid, never across a gap."""
    freqs = np.array([1.0, 1.1, 1.2, 1.3, 1.4, 1.5])
    f_inst = np.array([1.02, 1.12, 1.22, np.nan, 1.42, 1.52])
    tg = np.array([2.0, 2.1, 2.2, np.nan, 2.4, 2.5])
    out = D.group_times(freqs, f_inst, tg)
    assert np.isnan(out[0]) and np.isnan(out[3]) and np.isnan(out[4])  # below the first run, in the gap
    assert np.allclose(out[1:3], np.interp(np.log(freqs[1:3]), np.log(f_inst[:3]), tg[:3]))
    assert np.isclose(out[5], np.interp(np.log(1.5), np.log(f_inst[4:]), tg[4:]))
    f_inst[4] = 1.18  # the second run's instantaneous frequencies reach back over the gap into the first
    out = D.group_times(freqs, f_inst, tg)
    assert np.isnan(out[3]) and np.isfinite(out[4])  # it stays within its own frequencies: 1.2 Hz keeps the first's
    assert np.allclose(out[1:3], np.interp(np.log(freqs[1:3]), np.log(f_inst[:3]), tg[:3]))


def test_phase_velocity_of_exact_correlations():
    """Far field (>= 5 wavelengths): a few tenths of a percent; 3-5 wavelengths: within 1.5 % (the far-field phase
    pi/4 is an approximation of J0 there)."""
    dist = np.linspace(1.5, 11.0, 40)
    freqs = grid_freqs(1.0, 10.0)
    res = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings())
    c = np.array([r["c"] for r in res])
    ok = np.array([D.accepted(r["reason"], r["c"]) for r in res])
    lam = dist[:, None] * freqs[None, :] / C_TRUE(freqs)[None, :]
    err = c / C_TRUE(freqs)[None, :] - 1
    assert ok.sum() > 0.3 * ok.size
    far, mid = ok & (lam >= 5), ok & (lam >= 3) & (lam < 5)
    assert abs(np.median(err[ok])) < 0.003
    assert np.percentile(np.abs(err[far]), 95) < 0.004
    assert np.percentile(np.abs(err[mid]), 95) < 0.015


def test_phase_through_steep_dispersion_stays_on_its_cycle():
    """c falling from 1.9 to 1.2 km/s between 3 and 5 Hz (a low-velocity layer over a fast one): the group time of
    the envelope maximum at the filter centre is off by up to a period there; the phase-matched filter and the
    tracking take the group times at the instantaneous frequencies, so no pair slips by a cycle (with those at the
    filter centres 15 of the 40 pairs do, up to 14 % in c)."""
    steep = lambda f: 0.7 + 1.95 / (1 + (np.asarray(f) / 3.5) ** 3)
    dist = np.linspace(1.5, 11.0, 40)
    freqs = grid_freqs(1.0, 12.0)
    res = measure(dist, j0_correlations(dist, c=steep), freqs, steep(freqs), settings())
    c = np.array([r["c"] for r in res])
    ok = np.array([D.accepted(r["reason"], r["c"]) for r in res])
    err = c / steep(freqs)[None, :] - 1
    assert ok.sum() > 0.4 * ok.size
    assert np.abs(err[ok]).max() < 0.05


def test_a_wrong_reference_within_the_assumed_error_gives_the_same_cycle():
    """The cycle count is set where the path is at most 1 / (2 e) wavelengths: a reference 8 % off (e = 0.1) gives
    the same phase velocities."""
    dist = np.array([2.0, 4.0, 6.0])
    freqs = grid_freqs(1.0, 8.0)
    ccf = j0_correlations(dist)
    a = measure(dist, ccf, freqs, C_TRUE(freqs), settings())
    b = measure(dist, ccf, freqs, 1.08 * C_TRUE(freqs), settings(group_window=0.4))
    for ra, rb in zip(a, b):
        both = D.accepted(ra["reason"], ra["c"]) & D.accepted(rb["reason"], rb["c"])
        assert both.sum() >= 6 and np.allclose(ra["c"][both], rb["c"][both], rtol=2e-3)


def test_the_noise_window_leaves_out_the_taper():
    """The SNR's noise was taken up to the end of the branch, over the last second the filter bank tapers to zero:
    on a short lag window the noise came out low and the SNR high."""
    from lant.signal import taper_samples

    for maxlag, t_end in ((4.0, 2.0), (4.0, 9.0), (14.0, 3.0)):
        nt = int(maxlag * FS) + 1
        m = D.noise_window(nt, FS, t_end)
        tap = taper_samples(nt, FS)
        assert m.any() and not m[nt - tap :].any() and m[nt - tap - 1]


def test_path_too_long_for_the_cycle_count_is_not_measured():
    dist = np.array([12.0])
    freqs = grid_freqs(4.0, 10.0)  # 12 km at >= 4 Hz is > 5 wavelengths everywhere
    r = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings())[0]
    assert not D.accepted(r["reason"], r["c"]).any()
    assert ((r["reason"] & D.REASONS["cycle_ambiguous"]) > 0).any()


def test_rejection_figure_counts_only_the_first_reason(tmp_path, monkeypatch):
    from matplotlib.axes import Axes

    from lant.plotting import disp_figures

    r = D.REASONS
    phase = np.array([[0, 0], [r["path_short"] | r["snr"], 0], [r["snr"], r["snr"]], [r["no_data"]] * 2])
    group = np.array(
        [[0, 0], [r["no_reference"] | r["jackknife"], 0], [r["jackknife"], r["jackknife"]], [r["no_data"]] * 2]
    )
    layers = []
    monkeypatch.setattr(Axes, "stackplot", lambda ax, f, share, **kwargs: layers.append(share))
    disp_figures.rejections(
        dict(reason=phase, reason_u=group),
        phase == 0,
        group == 0,
        np.array([1.0, 2.0]),
        str(tmp_path / "rejections"),
        50,
    )
    assert len(layers) == 2
    for share in layers:
        np.testing.assert_allclose(share, 100 * np.array([[1, 2], [1, 0], [1, 1]]) / 3)
        np.testing.assert_allclose(share.sum(axis=0), 100)


def test_jackknife_of_identical_substacks_is_zero_and_rejection_works():
    dist = np.array([4.0])
    freqs = grid_freqs(1.0, 8.0)
    ccf = j0_correlations(dist)
    pos, neg = branches(ccf, FS, MAXLAG)
    sym = 0.5 * (pos + neg)
    r = measure(dist, ccf, freqs, C_TRUE(freqs), settings(max_jackknife_rel=0.02), [np.repeat(sym, 4, axis=0)])[0]
    ok = D.accepted(r["reason"], r["c"])
    assert ok.sum() >= 6 and np.nanmax(r["sigma"][ok]) < 1e-9
    noisy = sym + 0.3 * np.random.default_rng(1).standard_normal((4, sym.shape[1]))
    r2 = measure(dist, ccf, freqs, C_TRUE(freqs), settings(max_jackknife_rel=1e-6), [noisy])[0]
    assert ((r2["reason"] & D.REASONS["jackknife"]) > 0).any()


def test_one_curve_per_pair():
    dist = np.array([5.0])
    freqs = grid_freqs(1.0, 10.0)
    r = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings())[0]
    ok = D.accepted(r["reason"], r["c"])
    k = np.where(ok)[0]
    assert k.size and np.all(np.diff(k) == 1)  # one consecutive run


def test_fj_spectrum_peaks_on_the_curve():
    rng = np.random.default_rng(31)
    x, y = rng.uniform(-4, 4, 20), rng.uniform(-4, 4, 20)
    iu, ju = np.triu_indices(20, 1)
    dist = np.hypot(x[iu] - x[ju], y[iu] - y[ju])
    freqs = grid_freqs(1.0, 10.0)
    c = np.arange(1.0, 4.5, 0.005)
    img = fj.image(_spectra(j0_correlations(dist), freqs), dist, freqs, c)
    picks = fj.pick(img, c, freqs)
    ok = np.isfinite(picks)
    assert ok.sum() >= 20 and np.abs(picks[ok] / C_TRUE(freqs[ok]) - 1).max() < 0.015
    r = np.linspace(0.05, 10, 400)
    k = np.linspace(0.5, 6, 1101)
    assert abs(k[np.argmax(fj.fj_integral(j0(3.0 * r), r, k))] - 3.0) < 0.02  # a single J0 peaks at its k


def test_fj_integral_of_pairs_at_the_same_distance_does_not_depend_on_their_order():
    """Three pairs at 2 km with different spectra: the trapezoidal rule over sorted distances gave the middle one no
    weight, so the result depended on which came in the middle; they are averaged first."""
    r = np.array([1.0, 2.0, 2.0, 2.0, 3.0])
    X = np.array([0.2, 1.0, -0.5, 0.4, 0.1])
    k = np.array([0.5, 1.0, 2.0])
    want = fj.fj_integral(np.array([0.2, np.mean(X[1:4]), 0.1]), np.array([1.0, 2.0, 3.0]), k)
    for order in ([0, 1, 2, 3, 4], [0, 2, 3, 1, 4], [4, 3, 1, 2, 0]):
        assert np.allclose(fj.fj_integral(X[order], r[order], k), want)


def test_fj_spectrum_of_the_pairs_up_to_fj_max_distance():
    from lant.config import defaults

    dist = np.linspace(0.5, 10.0, 30)
    ccf = j0_correlations(dist)
    freqs = grid_freqs(1.0, 10.0)
    cfg = defaults()
    cfg["data"]["velocity_range_kms"] = [1.0, 4.0]
    cfg["disp"]["fj_max_distance_km"] = 6.0
    ref = reference.build(cfg, _spectra(ccf, freqs), dist, freqs, log=lambda *a: None)
    near = dist <= 6.0
    assert np.allclose(
        ref["fj_image"], fj.image(_spectra(ccf[near], freqs), dist[near], freqs, ref["fj_c"]), rtol=1e-12
    )
    cfg["disp"]["fj_max_distance_km"] = 0.6  # one pair
    with pytest.raises(ValueError, match="1 pair at 1 distance"):
        reference.build(cfg, _spectra(ccf, freqs), dist, freqs, log=lambda *a: None)
    cfg["disp"]["fj_max_distance_km"] = None  # three pairs of an equilateral triangle: one distance
    with pytest.raises(ValueError, match="3 pairs at 1 distance"):
        reference.build(cfg, _spectra(ccf[:3], freqs), np.full(3, 2.0), freqs, log=lambda *a: None)


def test_group_velocity_of_the_reference():
    f = grid_freqs(0.5, 8.0)
    assert np.allclose(reference.group_velocity(f, np.full(len(f), 2.0)), 2.0)
    c = C_TRUE(f)
    u = reference.group_velocity(f, c)
    assert np.all(u[1:-1] < c[1:-1])  # normal dispersion: group slower than phase


def test_matched_phase_reads_a_delayed_pulse():
    """A pulse delayed by t0 has phase travel time t0 (+ the pi/4 convention) at every frequency."""
    fs, t0 = 50.0, 3.0
    t = np.arange(int(14 * fs)) / fs
    f = grid_freqs(1.0, 8.0)
    sig = np.zeros(t.size)
    sig[int(t0 * fs)] = 1.0
    tp = D.matched_phase(sig[None, :], fs, f, np.full(len(f), t0), 5.0, phi0=0.0)[0]
    T = 1 / f
    assert np.allclose((tp - t0 + T / 2) % T - T / 2, 0, atol=1e-6)


def test_trace_follows_the_ridge_through_the_guide_points():
    """Two ridges; the faster one is the stronger in the middle of the band.  The largest value jumps to it, the
    ridge traced from guide points on the slower one stays there."""
    f = np.geomspace(1.0, 8.0, 37)
    c = np.linspace(0.5, 3.0, 401)
    slow, fast = 2.0 * f**-0.35, 2.6 * f**-0.2
    strong = np.where((f > 2.0) & (f < 4.0), 2.0, 0.5)
    img = np.exp(-(((c[None, :] - slow[:, None]) / 0.05) ** 2)) + strong[:, None] * np.exp(
        -(((c[None, :] - fast[:, None]) / 0.05) ** 2)
    )
    jumped = fj.pick(img, c, f)
    assert np.max(np.abs(jumped / slow - 1)) > 0.2
    traced = fj.trace(img, c, f, [(1.0, 2.0), (6.0, 2.0 * 6.0**-0.35)])
    assert np.max(np.abs(traced / slow - 1)) < 0.01


def test_guided_ridge_uses_the_later_guide_across_a_gap():
    f = np.geomspace(1.0, 3.0, 24)
    c = np.linspace(0.6, 3.0, 481)
    slow = 2.0 * f**-0.45
    flat = np.full_like(slow, 1.72)
    img = np.exp(-(((c - slow[:, None]) / 0.009) ** 2))
    img[8:18] += 1.5 * np.exp(-(((c - flat[8:18, None]) / 0.01) ** 2))
    img[11] = 0
    traced = fj.trace(img, c, f, [(f[0], slow[0]), (f[20], slow[20])])
    assert np.isnan(traced[11])
    np.testing.assert_allclose(traced[:8], slow[:8], atol=0.012)
    np.testing.assert_allclose(traced[12:], slow[12:], atol=0.012)


def test_rlowess_stays_within_the_values_at_a_scattered_end_of_a_smooth_curve():
    """A smooth curve whose few long-period values scatter: the median residual of all values is tiny, the robust
    refit weighs every neighbour of the scattered end down to zero, and a line through what is left was undetermined
    (the least-squares minimum-norm intercept fell towards 0: 2.6 km/s became 0.8)."""
    x = np.r_[np.linspace(0.2, 2.0, 40), [2.27, 2.4, 2.6, 2.8, 3.0, 3.1]]  # periods (s)
    y = np.r_[1.0 + 0.7 * np.linspace(0, 1, 40), [2.6, 2.88, 2.44, 2.48, 3.22, 2.53]]
    out = fj.rlowess(x, y)
    assert out[-6:].min() > 2.3 and out[-6:].max() < 3.3


def test_rlowess_keeps_a_line_and_drops_an_outlier():
    """Local linear regression reproduces a line; on picks with small scatter, the robust refits take an isolated
    outlier out, also at the end of a short band (11 frequencies).  (On an exact line the residuals are rounding error
    and the refits stop, as in the lowess of R.)"""
    x = np.linspace(0.1, 1.2, 40)
    y = 3.0 - 0.8 * x
    assert np.allclose(fj.rlowess(x, y), y, atol=1e-9)
    noisy = y + np.random.default_rng(0).normal(0, 0.005, x.size)
    short = noisy[:11].copy()
    short[0] *= 1.3
    assert abs(fj.rlowess(x[:11], short)[0] - y[0]) < 0.005
    bad = noisy.copy()
    bad[20] *= 1.5
    out = fj.rlowess(x, bad)
    assert abs(out[20] - y[20]) < 0.005 and np.max(np.abs(np.delete(out - y, 20))) < 0.01


def test_smooth_curve_interpolates_inside_and_does_not_extrapolate():
    f = np.geomspace(1.0, 8.0, 13)
    picks = 2.0 * f**-0.2
    picks[[0, 6]] = np.nan
    c = fj.smooth_curve(f, picks)
    assert np.isnan(c[0]) and np.all(np.isfinite(c[1:]))
    # a local line on a curved band of 11 picks: within 1 % (a reference is used within its assumed error, >= 10 %)
    assert np.allclose(c[1:], 2.0 * f[1:] ** -0.2, rtol=1e-2)


@pytest.mark.parametrize("bad", [0.0, -1.0])
def test_smooth_curve_needs_picks(bad):
    with pytest.raises(RuntimeError):
        fj.smooth_curve(np.array([1.0, 2.0, 3.0]), np.array([np.nan, np.nan, 2.0 + bad]))


def test_delete_one_stacks_of_a_pair_with_one_sub_stack():
    """A pair whose data all come from one sub-stack has no delete-one stack (and so no jackknife error)."""
    nlag = 2 * int(MAXLAG * FS) + 1
    x = np.random.default_rng(0).standard_normal(nlag)
    subs = np.array([x, np.zeros(nlag), np.zeros(nlag)])
    sets = D.delete_one_stacks(10 * x, 10.0, subs, np.array([10.0, 0.0, 0.0]), FS, MAXLAG, int(MAXLAG * FS) + 1)
    assert sets.shape == (0, int(MAXLAG * FS) + 1)
    sets = D.delete_one_stacks(
        10 * x + 5 * x,
        15.0,
        np.array([x, x, np.zeros(nlag)]),
        np.array([10.0, 5.0, 0.0]),
        FS,
        MAXLAG,
        int(MAXLAG * FS) + 1,
    )
    assert sets.shape[0] == 2 and np.allclose(sets[0], sets[1])


def test_rising_reference_is_reported():
    from lant import reference

    f = np.geomspace(1, 8, 13)
    c = 2.0 * f**-0.3
    assert reference.rising(f, c, reference.group_velocity(f, c)) == []
    c[5:8] = c[4] * np.array([1.01, 1.02, 1.01])  # a bump: c rises with frequency
    bands = reference.rising(f, c, reference.group_velocity(f, c))
    assert len(bands) == 1 and f[4] <= bands[0][0] <= bands[0][1] <= f[8]
    c = 1.0 * f**1.5  # rising steeply (d ln c / d ln f > 1): U < 0, which U > c alone missed
    assert (reference.group_velocity(f, c) < 0).all() and reference.rising(f, c, reference.group_velocity(f, c))


def test_rise_below_the_resolution_is_not_reported():
    from lant import reference

    f = np.geomspace(1, 8, 13)
    c = 2.0 * f**-0.3
    c[5:8] = c[4] + np.array([0.003, 0.005, 0.003])  # a rise of half a velocity step of 0.01 km/s
    u = reference.group_velocity(f, c)
    assert reference.rising(f, c, u) and not reference.rising(f, c, u, resolved=0.01)


def test_pair_references_of_a_3d_model(tmp_path):
    """lant inv's vs_model.csv as reference: laterally uniform -> the 1-D phase velocity for every pair; two halves
    of different Vs -> a pair inside one half gets that half's phase velocity."""
    from lant.inversion.start_model import phase_velocity

    lon, lat, dep = np.linspace(105.0, 105.04, 9), np.linspace(35.0, 35.04, 9), np.array([0.0, 0.2, 0.5, 1.0])
    vs1 = np.array([1.0, 1.5, 2.0, 2.5])
    freqs = np.arange(1.0, 9.0)
    c1 = phase_velocity(dep, vs1, 1 / freqs)
    c2 = phase_velocity(dep, 1.2 * vs1, 1 / freqs)
    coords = dict(lon1=[105.005, 105.025], lat1=[35.01, 35.01], lon2=[105.015, 105.035], lat2=[35.03, 35.03])
    for name, scale in (("uniform", lambda x: 1.0), ("halves", lambda x: 1.0 if x < 105.02 else 1.2)):
        p = tmp_path / ("%s.csv" % name)
        with open(p, "w") as fh:
            fh.write("lon,lat,depth_km,vs_kms,dvs_percent,dws\n")
            for x in lon:
                for y in lat:
                    for z, v in zip(dep, vs1):
                        fh.write("%.4f,%.4f,%.3f,%.5f,0,1\n" % (x, y, z, v * scale(x)))
        assert reference.is_3d(str(p))
        c, u = reference.pair_curves(str(p), coords, freqs)
        if name == "uniform":
            assert np.allclose(c, c1[None, :], rtol=1e-5)
        else:
            assert np.allclose(c[0], c1, rtol=1e-5) and np.allclose(c[1], c2, rtol=1e-5)
        assert np.all(u < c)
        # 8 cores for 1 or 2 distinct columns: as many workers as columns, one BLAS thread each; the same values
        assert np.array_equal(reference.pair_curves(str(p), coords, freqs, n_cores=8)[0], c)


def test_a_3d_reference_reminds_to_use_it_once(tmp_path):
    """Reading a 3-D model as the reference logs that it is meant for one more lant disp, not for iterating."""
    p = tmp_path / "vs_model.csv"
    with open(p, "w") as fh:
        fh.write("lon,lat,depth_km,vs_kms,dvs_percent,dws\n")
        for x in (105.0, 105.02):
            for y in (35.0, 35.02):
                for z, v in ((0.0, 1.0), (0.5, 2.0)):
                    fh.write("%.4f,%.4f,%.3f,%.5f,0,1\n" % (x, y, z, v))
    said = []
    coords = dict(lon1=[105.005], lat1=[35.005], lon2=[105.015], lat2=[35.015])
    reference.pair_curves(str(p), coords, np.array([2.0, 3.0]), log=said.append)
    assert any(m.startswith("NOTE") and "one more lant disp" in m for m in said)


def test_run_against_the_previous_dispersion_table(tmp_path):
    """A value moved by one cycle (r / c changed by a period) counts as moved, one changed by 1 % not; values only
    in one of the two runs are new or no longer accepted.  Node names such as 001 stay text."""
    from lant import disp_run

    freqs = np.array([2.0, 4.0])
    dist = np.array([3.0, 5.0])
    sta1, sta2 = ["001", "001"], ["002", "003"]
    coords = {k: np.zeros(2) for k in ("lon1", "lat1", "lon2", "lat2")}
    c = np.array([[1.5, 1.2], [1.5, 1.2]])
    m = {"c": c, "sigma": np.zeros((2, 2)), "u": np.full((2, 2), np.nan), "u_sigma": np.zeros((2, 2))}
    m["snr"] = np.full((2, 2), 20.0)
    ok = np.array([[True, True], [True, False]])
    path = str(tmp_path / "dispersion.csv")
    assert disp_run.against_previous(path, ok, c, freqs, sta1, sta2, dist) is None
    m["u"][1, 1] = 0.9  # a row with a group velocity only: c_kms empty
    disp_run.write_table(path, ok, np.array([[False, False], [False, True]]), m, freqs, sta1, sta2, coords, dist)
    c2 = c.copy()
    c2[0, 0] = dist[0] / (dist[0] / c[0, 0] - 1 / freqs[0])  # one cycle earlier
    c2[0, 1] *= 1.01
    ok2 = np.array([[True, True], [False, True]])
    assert disp_run.against_previous(path, ok2, c2, freqs, sta1, sta2, dist) == (2, 1, 1, 1)


def test_substacks_of_pairs_missing_on_some_days(tmp_path):
    """Day files hold their own pairs (by stack index); a pair absent from a day has zeros and count 0 there."""
    import h5py

    files = []
    for d, pairs in enumerate(([0, 2, 5], [2, 3])):
        f = str(tmp_path / ("day%d.h5" % d))
        with h5py.File(f, "w") as h:
            h["pair"] = np.array(pairs)
            h["ccf"] = np.array([[[10 * p + s] * 3 for p in pairs] for s in range(2)], np.float32)
            h["count"] = np.array([[p + 1 for p in pairs]] * 2, np.int32)
        files.append(f)
    h5py.File(str(tmp_path / "stack.h5"), "w").close()
    D._init(dict(stack=str(tmp_path / "stack.h5"), day_files=files, nlag=3))
    ccf, cnt = D._substacks(np.array([2, 3, 4]))
    assert ccf.shape == (4, 3, 3) and cnt.shape == (4, 3)
    assert ccf[:, :, 0].tolist() == [[20, 0, 0], [21, 0, 0], [20, 30, 0], [21, 31, 0]]
    assert cnt.tolist() == [[3, 0, 0], [3, 0, 0], [3, 4, 0], [3, 4, 0]]


def test_a_disp_worker_does_not_hold_every_day_file_open(tmp_path):
    """The workers kept every day file open: a survey of more days than the file-handle limit stopped (EMFILE)."""
    import os

    import h5py

    files = []
    for d in range(40):
        files.append(str(tmp_path / ("day%02d.h5" % d)))
        with h5py.File(files[-1], "w") as h:
            h["pair"], h["ccf"], h["count"] = np.array([0]), np.ones((1, 1, 3), np.float32), np.ones((1, 1), np.int32)
    h5py.File(str(tmp_path / "stack.h5"), "w").close()
    before = len(os.listdir("/proc/self/fd"))
    D._init(dict(stack=str(tmp_path / "stack.h5"), day_files=files, nlag=3))
    D._substacks(np.array([0]))
    assert len(os.listdir("/proc/self/fd")) <= before + 1  # the stack only
    D.G["stack_file"].close()


def test_fj_cache_reuse_and_invalidation(tmp_path):
    import os

    import h5py

    from lant import config, disp_run

    stack = str(tmp_path / "stack.h5")
    with h5py.File(stack, "w") as h:
        h["x"] = np.zeros(2)
    st = os.stat(stack)
    freqs = np.array([1.0, 2.0, 4.0])
    c_scan = np.array([1.0, 2.0, 3.0])
    img = np.arange(9.0).reshape(3, 3)
    fj_path = str(tmp_path / "fj.h5")
    with h5py.File(fj_path, "w") as h:
        h["freqs"], h["c"], h["image"] = freqs, c_scan, img
        h.attrs["stack_size"] = st.st_size
        h.attrs["stack_mtime"] = st.st_mtime_ns
        h.attrs["fj_max_distance_km"] = -1.0
    assert disp_run._reusable_fj(fj_path, stack, freqs, c_scan, None) is None  # of lant <= 3.2: |I|
    with h5py.File(fj_path, "a") as h:
        h.attrs["fj_format"] = disp_run.FJ_FORMAT

    got = disp_run._reusable_fj(fj_path, stack, freqs, c_scan, None)
    assert got is not None and np.allclose(got, img)
    assert disp_run._reusable_fj(fj_path, stack, np.array([1.0, 2.0, 5.0]), c_scan, None) is None
    assert disp_run._reusable_fj(fj_path, stack, freqs, np.array([1.0, 2.0]), None) is None
    assert disp_run._reusable_fj(fj_path, stack, freqs, c_scan, 5.0) is None

    cfg = config.defaults()
    cfg["data"]["velocity_range_kms"] = [1.0, 3.0]
    cfg["disp"]["reference"] = "file"
    curve = str(tmp_path / "ref.txt")
    np.savetxt(curve, np.c_[[0.5, 5.0], [2.5, 1.5]])
    cfg["disp"]["reference_file"] = curve
    c_grid = reference.scan_velocities(cfg["data"]["velocity_range_kms"])
    fake_img = np.ones((len(freqs), len(c_grid)))
    msgs = []
    out = reference.build(cfg, None, None, freqs, log=msgs.append, fj_image=fake_img)
    assert out["fj_image"] is fake_img and any("reused from fj.h5" in m for m in msgs)


def test_stack_spectra_read_in_blocks(tmp_path):
    """The F-J spectra of the stack, read a block of pairs at a time instead of the whole stack in memory."""
    import h5py

    ccf = np.random.default_rng(3).standard_normal((7, 41)).astype(np.float32)
    with h5py.File(str(tmp_path / "stack.h5"), "w") as h:
        h["ccf"] = ccf
        h.attrs["fs"] = FS
    f = np.array([1.0, 2.5, 4.0])
    rows = np.array([0, 2, 3, 6])
    X = fj.stack_spectra(str(tmp_path / "stack.h5"), rows, f, block=3)
    assert np.allclose(X, fj.spectrum_at(ccf[rows], np.arange(-20, 21) / FS, f), rtol=1e-12)


def test_fj_picks_look_inside_the_velocity_range():
    """The largest value of the whole scan was taken and dropped when outside data.velocity_range_kms, so a peak
    inside the range behind a larger one outside was missed."""
    c = np.arange(0.5, 4.5, 0.01)
    img = (np.exp(-(((c - 2.0) / 0.05) ** 2)) + 2 * np.exp(-(((c - 4.0) / 0.05) ** 2)))[None, :]
    picks = reference.fj_picks(img, c, np.array([2.0]), None, None, [1.0, 3.0])
    assert np.isclose(picks[0], 2.0)


def test_spatial_aliasing_of_a_line():
    """A line 0.1 km between stations: pair distances are multiples of 0.1 km, the F-J spectrum is aliased above
    c / 0.2 km (Wang et al. 2019, eq. 14)."""
    from lant import disp_run

    lon = 117.0 + np.arange(10) * 0.1 / 85.0  # 0.1 km apart at 40 degrees
    coords = dict(lon1=lon[:-1], lat1=np.full(9, 40.0), lon2=lon[1:], lat2=np.full(9, 40.0))
    spacing = disp_run.station_spacing(coords)
    assert abs(spacing - 0.1) < 0.002
    f = grid_freqs(1.0, 10.0)
    assert reference.line_alias_frequency(f, np.full(f.size, 1.0), 0.1) == 5.5  # the first grid frequency above 5
    assert reference.line_alias_frequency(f, np.full(f.size, 3.0), 0.1) is None


def test_fj_spectrum_negative_side_lobes_give_no_ridge():
    rng = np.random.default_rng(31)
    x, y = rng.uniform(-4, 4, 20), rng.uniform(-4, 4, 20)
    iu, ju = np.triu_indices(20, 1)
    dist = np.hypot(x[iu] - x[ju], y[iu] - y[ju])
    ccf = j0_correlations(dist)
    f = np.array([2.0])
    c = np.arange(1.0, 4.5, 0.005)
    L = int(MAXLAG * FS)
    X = fj.spectrum_at(ccf, np.arange(-L, L + 1) / FS, f)[:, 0]
    I = fj.fj_integral(X, dist, 2 * np.pi * f[0] / c)
    lobe = int(np.argmin(I))  # the deepest negative side lobe: |I| makes it a peak
    assert I[lobe] < -0.2 * I.max() and 0 < lobe < len(c) - 1
    img = fj.image(_spectra(ccf, f), dist, f, c)[0]
    assert img[lobe] == 0 and img.min() == 0
    assert np.array_equal(img, np.maximum(I, 0))
    assert abs(c[np.argmax(img)] / C_TRUE(2.0) - 1) < 0.015


def one_way_correlations(az, dist, toward=60.0, c=2.5, f0=2.0, spread=30.0):
    """Correlations of plane waves travelling towards azimuths within toward +- spread degrees (noise from one side):
    each wave arrives at lag dist cos(az - psi) / c (positive: from station 1 to station 2); Ricker pulses of
    f0, summed over psi."""
    lag = (np.arange(2 * int(MAXLAG * FS) + 1) - int(MAXLAG * FS)) / FS
    out = np.zeros((len(dist), lag.size))
    for psi in np.radians(toward + np.linspace(-spread, spread, 61)):
        tau = dist[:, None] * np.cos(np.radians(az)[:, None] - psi) / c
        a = (np.pi * f0 * (lag[None, :] - tau)) ** 2
        out += (1 - 2 * a) * np.exp(-a)
    return out + 0.02 * np.abs(out).max() * np.random.default_rng(5).standard_normal(out.shape)


def test_stronger_branch_follows_the_noise_direction_whatever_the_station_order():
    """Shuffled station names: pairs are (i < j) of the sorted names as in lant cc, so a pair's positive lags point
    either way along its path; the branch chosen must be the one the noise travels along (positive when the noise
    travels from station 1 to station 2), and swapping the stations must swap the branch."""
    from lant.correlate import pairs_of

    rng = np.random.default_rng(7)
    n = 16
    lon, lat = 117.0 + rng.uniform(0, 0.08, n), 40.0 + rng.uniform(0, 0.06, n)
    names = ["S%03d" % k for k in rng.permutation(n)]  # names unrelated to the positions
    coords = {s: dict(lon=lon[k], lat=lat[k]) for k, s in enumerate(names)}
    srt = sorted(names)
    iu, ju, dist, az = pairs_of(srt, coords)
    ccf = one_way_correlations(az, dist)
    pos, neg = branches(ccf, FS, MAXLAG)
    vel = (3.5, 1.5)
    cosine = np.cos(np.radians(az - 60.0))
    clear = (np.abs(cosine) >= 0.5) & (dist >= 2.0)  # the stationary path within the sector; signal off zero lag
    assert clear.sum() >= 30 and (cosine[clear] > 0).any() and (cosine[clear] < 0).any()
    for q in np.where(clear)[0]:
        side = D.side_of(pos[q], neg[q], dist[q], FS, vel, 1.0, "stronger")
        assert side == (1 if cosine[q] > 0 else -1)
        assert D.side_of(neg[q], pos[q], dist[q], FS, vel, 1.0, "stronger") == -side  # stations swapped
        assert D.side_of(pos[q], neg[q], dist[q], FS, vel, 1.0, "symmetric") == 0
        assert np.array_equal(D.one_sided(pos[q], neg[q], side), pos[q] if side == 1 else neg[q])


def test_delete_one_stacks_keep_the_side_of_the_stack():
    """With disp.branch: stronger the delete-one-group stacks use the branch chosen on the full stack."""
    nlag = 2 * int(MAXLAG * FS) + 1
    nt = int(MAXLAG * FS) + 1
    subs = np.random.default_rng(3).standard_normal((3, nlag))
    wts = np.array([4.0, 5.0, 6.0])
    total = (wts[:, None] * subs).sum(0)
    for side in (1, -1, 0):
        sets = D.delete_one_stacks(total, wts.sum(), subs, wts, FS, MAXLAG, nt, side)
        for s in range(3):
            p, n = branches(((total - wts[s] * subs[s]) / (wts.sum() - wts[s]))[None, :], FS, MAXLAG)
            assert np.allclose(sets[s], D.one_sided(p[0], n[0], side))


def test_lant_disp_with_the_stronger_branch(tmp_path):
    """lant disp end to end on 6 stations with noise from one side (one branch of the exact correlation per pair, 3
    sub-stacks): every pair measured on the branch the noise travels along, side written to measurements.h5, the
    pair figures drawn; 2 cores (the worker pool)."""
    import glob

    import h5py

    from lant import config, disp_run
    from lant.correlate import pairs_of
    from lant.step import Step

    km = np.array([[0, 0], [6, 1], [2, 7], [9, 8], [4, 3.5], [11, 2]], float)
    names = ["N%d" % k for k in (4, 1, 5, 0, 3, 2)]  # names unrelated to the positions
    coords = {s: dict(lon=117.0 + x / 85.0, lat=40.0 + y / 111.0) for s, (x, y) in zip(names, km)}
    srt = sorted(names)
    iu, ju, dist, az = pairs_of(srt, coords)
    side = np.where(np.cos(np.radians(az - 60.0)) > 0, 1, -1)  # noise travelling towards 60 degrees
    L = int(MAXLAG * FS)
    ccf = j0_correlations(dist)
    for q in range(len(dist)):
        ccf[q, L + 1 :] *= side[q] == 1
        ccf[q, :L] *= side[q] == -1
    rng = np.random.default_rng(2)
    subs = ccf[None] + 0.01 * rng.standard_normal((3,) + ccf.shape)
    cc = tmp_path / "out" / "2_cc" / "data"
    (cc / "days").mkdir(parents=True)
    with h5py.File(str(cc / "stack.h5"), "w") as h:
        h["ccf"], h["count"], h["dist_km"], h["az_deg"] = subs.mean(0), np.full(len(dist), 30), dist, az
        h["sta1"], h["sta2"] = np.array([srt[i] for i in iu], "S"), np.array([srt[j] for j in ju], "S")
        for k, idx in (("1", iu), ("2", ju)):
            h["lon" + k] = np.array([coords[srt[i]]["lon"] for i in idx])
            h["lat" + k] = np.array([coords[srt[i]]["lat"] for i in idx])
        h.attrs.update(fs=FS, maxlag=MAXLAG, fmin=0.4, fmax=16.0)
        h["days"] = np.array(["2026-01-0%d.h5" % (d + 1) for d in range(3)], "S")
    for d in range(3):
        with h5py.File(str(cc / "days" / ("2026-01-0%d.h5" % (d + 1))), "w") as h:
            h["pair"], h["ccf"], h["count"] = np.arange(len(dist)), subs[d][None], np.full((1, len(dist)), 10)
    f = grid_freqs(0.5, 10.0)
    np.savetxt(str(tmp_path / "curve.txt"), np.c_[f, C_TRUE(f)])
    (tmp_path / "config.yaml").write_text(
        "output_dir: out\ndata:\n  velocity_range_kms: [1.5, 3.5]\ndisp:\n  fmin_hz: 1.0\n  fmax_hz: 4.0\n"
        "  reference: file\n  reference_file: curve.txt\n  branch: stronger\ncores: 2\nplots:\n  dpi: 50\n"
    )
    cfg = config.load(str(tmp_path / "config.yaml"))
    for folder, sec in (("1_clean", "clean"), ("2_cc", "cc")):  # the steps before lant disp finished
        with Step(cfg, folder, ["data", sec]):
            pass
    disp_run.run(cfg)
    out = tmp_path / "out" / "3_disp"
    with h5py.File(str(out / "data" / "measurements.h5"), "r") as h:
        assert np.array_equal(h["side"][:], side) and h.attrs["branch"] == "stronger"
        c, ok = h["c"][:], D.accepted(h["reason"][:], h["c"][:])
    assert ok.sum() >= 20 and np.abs(c[ok] / C_TRUE(grid_freqs(1.0, 4.0))[np.where(ok)[1]] - 1).max() < 0.02
    assert glob.glob(str(out / "figures" / "pair_*.png"))


def test_mfj_spectrum_reduces_sidelobes_and_recovers_curve():
    """Modified F-J (causal cosine+sine with J0 and Y0) suppresses off-ridge sidelobes and recovers c(f) accurately."""
    rng = np.random.default_rng(31)
    x, y = rng.uniform(-4, 4, 25), rng.uniform(-4, 4, 25)
    iu, ju = np.triu_indices(25, 1)
    dist = np.hypot(x[iu] - x[ju], y[iu] - y[ju])
    freqs = grid_freqs(1.0, 8.0)
    ccf = j0_correlations(dist)
    c_grid = np.arange(1.0, 4.5, 0.01)

    img_std = fj.image(_spectra(ccf, freqs), dist, freqs, c_grid)
    X_mfj = fj.causal_spectra_at(ccf, FS, MAXLAG, freqs)
    img_mfj = fj.image(X_mfj, dist, freqs, c_grid)
    picks_mfj = fj.pick(img_mfj, c_grid, freqs)
    ok = np.isfinite(picks_mfj)
    assert ok.sum() >= 25
    assert np.median(np.abs(picks_mfj[ok] / C_TRUE(freqs[ok]) - 1)) < 0.003

    sl_std = [
        img_std[i, np.abs(c_grid - C_TRUE(f)) > 0.3].max() / (img_std[i].max() + 1e-30) for i, f in enumerate(freqs)
    ]
    sl_mfj = [
        img_mfj[i, np.abs(c_grid - C_TRUE(f)) > 0.3].max() / (img_mfj[i].max() + 1e-30) for i, f in enumerate(freqs)
    ]
    assert np.mean(sl_mfj) < np.mean(sl_std)


def test_sub_sample_instantaneous_frequency():
    """Sub-sample interpolation of instantaneous frequency on a linear chirp is accurate at fractional samples."""
    fs = 50.0
    t = np.arange(40) / fs
    f0, k_chirp = 4.0, 8.0
    an = np.exp(2j * np.pi * (f0 * t + 0.5 * k_chirp * t**2))
    j, frac = 15, 0.35
    f_exact = f0 + k_chirp * (j + frac) / fs
    f_sub = D.instantaneous_frequency(an, j, fs, frac=frac)
    f_int = D.instantaneous_frequency(an, j, fs, frac=0.0)
    assert abs(f_sub - f_exact) < 1e-3
    assert abs(f_sub - f_exact) < 0.2 * abs(f_int - f_exact)


def test_wavelength_adaptive_alpha_reduces_steep_group_bias():
    """On steep dispersion, wavelength-adaptive alpha cuts L2 group-velocity bias compared to distance-only alpha."""
    steep = lambda f: 0.7 + 1.95 / (1 + (np.asarray(f) / 3.5) ** 3)
    ff = np.exp(np.linspace(np.log(0.3), np.log(30.0), 20000))
    c_ff = steep(ff)
    u_true_fn = lambda f: np.interp(f, ff, c_ff / (1 - ff / c_ff * np.gradient(c_ff, ff)))

    dist = np.linspace(2.0, 10.0, 20)
    freqs = grid_freqs(1.0, 12.0)
    ccf = j0_correlations(dist, c=steep)
    c_ref = steep(freqs)
    u_true = u_true_fn(freqs)

    res_dist = measure(dist, ccf, freqs, c_ref, settings(alpha_mode="distance", phase_match_isolate=False))
    res_wl = measure(dist, ccf, freqs, c_ref, settings(alpha_mode="wavelength", phase_match_isolate=False))

    eu_dist = np.array([np.abs(r["u"] / u_true - 1) for r in res_dist])
    ok_dist = np.array([D.accepted(r["reason_u"], r["u"]) for r in res_dist])
    eu_wl = np.array([np.abs(r["u"] / u_true - 1) for r in res_wl])
    ok_wl = np.array([D.accepted(r["reason_u"], r["u"]) for r in res_wl])
    assert ok_wl.sum() >= ok_dist.sum()
    assert np.median(eu_wl[ok_wl]) < 0.5 * np.median(eu_dist[ok_dist])


def test_phase_match_isolate_preserves_bandwidth_and_suppresses_overtone():
    """Two-pass AFTAN phase-matched isolation preserves bandwidth on 1-mode data and improves U on 2-mode data."""
    steep = lambda f: 0.7 + 1.95 / (1 + (np.asarray(f) / 3.5) ** 3)
    ff = np.exp(np.linspace(np.log(0.3), np.log(30.0), 20000))
    c_ff = steep(ff)
    u_true_fn = lambda f: np.interp(f, ff, c_ff / (1 - ff / c_ff * np.gradient(c_ff, ff)))

    dist = np.linspace(2.0, 10.0, 20)
    freqs = grid_freqs(1.0, 12.0)
    c_ref = steep(freqs)
    u_true = u_true_fn(freqs)

    ccf1 = j0_correlations(dist, c=steep)
    r_no = measure(dist, ccf1, freqs, c_ref, settings(phase_match_isolate=False))
    r_iso = measure(dist, ccf1, freqs, c_ref, settings(phase_match_isolate=True))
    n_no = sum(D.accepted(r["reason"], r["c"]).sum() for r in r_no)
    n_iso = sum(D.accepted(r["reason"], r["c"]).sum() for r in r_iso)
    assert n_iso >= 0.98 * n_no

    L = int(MAXLAG * FS)
    nfft = 2 * L
    f_fft = np.fft.rfftfreq(nfft, 1 / FS)
    m = (f_fft >= 0.4) & (f_fft <= 16.0)
    tap = np.ones(m.sum())
    tap[:20] = 0.5 - 0.5 * np.cos(np.pi * np.arange(20) / 20)
    tap[-20:] = tap[:20][::-1]
    ccf2 = np.zeros((len(dist), 2 * L + 1))
    for q, d in enumerate(dist):
        S = np.zeros(len(f_fft))
        S[m] = (
            j0(2 * np.pi * f_fft[m] * d / steep(f_fft[m]))
            + 0.6 * j0(2 * np.pi * f_fft[m] * d / (1.35 * steep(f_fft[m])))
        ) * tap
        x = np.fft.irfft(S, nfft)
        ccf2[q] = np.r_[x[-L:], x[: L + 1]]
    ccf2 /= np.abs(ccf2).max(axis=1, keepdims=True)

    r2_no = measure(dist, ccf2, freqs, c_ref, settings(phase_match_isolate=False))
    r2_iso = measure(dist, ccf2, freqs, c_ref, settings(phase_match_isolate=True))
    eu_no = np.array([np.abs(r["u"] / u_true - 1) for r in r2_no])
    ok_no = np.array([D.accepted(r["reason_u"], r["u"]) for r in r2_no])
    eu_iso = np.array([np.abs(r["u"] / u_true - 1) for r in r2_iso])
    ok_iso = np.array([D.accepted(r["reason_u"], r["u"]) for r in r2_iso])
    assert np.percentile(eu_iso[ok_iso], 95) <= np.percentile(eu_no[ok_no], 95)


def test_hankel_correction_near_field():
    """Exact Hankel phase correction matches hankel2(0, kr) and vanishes in the far field."""
    from scipy.special import hankel2

    dist = 2.0
    freqs = np.array([1.0, 2.0, 5.0, 20.0])
    c_true = np.full_like(freqs, 2.0)
    kr_true = 2 * np.pi * freqs * dist / c_true
    dphi = np.angle(hankel2(0, kr_true) * np.conj(np.sqrt(2 / (np.pi * kr_true)) * np.exp(-1j * (kr_true - np.pi / 4))))
    c_far = 2 * np.pi * freqs * dist / (kr_true - dphi)
    c_corr = D.hankel_correct(c_far, freqs, dist)
    assert np.allclose(c_corr, c_true, rtol=1e-10)
    assert abs(c_corr[-1] - c_far[-1]) < 1e-4


def test_fj_cache_invalidates_on_fj_method_change(tmp_path):
    """Changing disp.fj_method between fj and mfj invalidates the cached fj.h5."""
    import os

    import h5py

    from lant import disp_run

    stack = str(tmp_path / "stack.h5")
    with h5py.File(stack, "w") as h:
        h["x"] = np.zeros(2)
    st = os.stat(stack)
    freqs = np.array([1.0, 2.0, 4.0])
    c_scan = np.array([1.0, 2.0, 3.0])
    img = np.ones((3, 3))
    fj_path = str(tmp_path / "fj.h5")
    with h5py.File(fj_path, "w") as h:
        h["freqs"], h["c"], h["image"] = freqs, c_scan, img
        h.attrs["fj_format"] = disp_run.FJ_FORMAT
        h.attrs["fj_method"] = "mfj"
        h.attrs["stack_size"] = st.st_size
        h.attrs["stack_mtime"] = st.st_mtime_ns
        h.attrs["fj_max_distance_km"] = -1.0
    assert disp_run._reusable_fj(fj_path, stack, freqs, c_scan, None, "mfj") is not None
    assert disp_run._reusable_fj(fj_path, stack, freqs, c_scan, None, "fj") is None


@pytest.mark.parametrize("isolate", [False, True])
def test_group_jackknife_uses_same_filter_for_identical_stacks(isolate):
    """When nsub == nf the filter widths still belong to the frequencies, not the sub-stacks."""
    dist = np.array([4.0])
    freqs = grid_freqs(2.2, 4.0)
    ccf = j0_correlations(dist)
    pos, neg = branches(ccf, FS, MAXLAG)
    sym = 0.5 * (pos + neg)
    subsets = np.repeat(sym, len(freqs), axis=0)
    p = settings(min_points=2, phase_match_isolate=isolate, max_jackknife_rel=0.02)
    r = measure(dist, ccf, freqs, C_TRUE(freqs), p, [subsets])[0]
    ok = D.accepted(r["reason_u"], r["u"])
    assert ok.sum() >= 3
    assert np.max(r["u_sigma"][ok]) < 1e-12


def test_automatic_fj_ridge_uses_both_sides_of_a_stronger_mode():
    """A louder overtone in the middle should not pull the whole curve off the continuous ridge."""
    from lant.config import defaults

    cfg = defaults()
    cfg["data"]["velocity_range_kms"] = [0.8, 3.0]
    c = reference.scan_velocities(cfg["data"]["velocity_range_kms"])
    f = np.geomspace(1.0, 8.0, 37)
    slow = 2.0 * f**-0.35
    fast = 2.6 * f**-0.2
    strength = np.where((f > 2.0) & (f < 4.0), 2.0, 0.5)
    img = np.exp(-(((c - slow[:, None]) / 0.05) ** 2)) + strength[:, None] * np.exp(
        -(((c - fast[:, None]) / 0.05) ** 2)
    )
    img *= np.geomspace(0.001, 1000, len(f))[:, None]

    def picks():
        return reference.build(cfg, None, None, f, log=lambda _: None, fj_image=img)["fj_picks"]

    assert np.max(abs(picks() / slow - 1)) < 0.001
    cfg["disp"]["fj_smoothness"] = 0
    assert np.max(abs(picks() / slow - 1)) > 0.2
    cfg["disp"].update(fj_smoothness=10, fj_points=[[1.0, 2.6]])
    assert np.max(abs(picks() / fast - 1)) < 0.001


def test_fj_ridge_restarts_after_gap_and_obeys_limits():
    c = np.arange(0.5, 4.1, 0.1)
    f = np.arange(1.0, 8.0)
    img = np.zeros((len(f), len(c)))
    img[:, 30] = 100  # outside the requested velocity range
    img[1:3, 10] = 1
    img[3, 6] = 3  # edge of the allowed scan, no interior peak
    img[4:, 10] = 0.9
    img[4:, 20] = 1.0
    picks = reference.fj_picks(img, c, f, None, [2, 6], [c[6], c[26]], smoothness=10)
    np.testing.assert_allclose(picks, [np.nan, 1.5, 1.5, np.nan, 2.5, 2.5, np.nan])


def test_isolated_filter_width_respects_short_paths_and_distance_mode():
    f = np.array([1.0, 2.0, 4.0, 8.0, 25.0])
    c = np.full_like(f, 2.0)
    first = D.alpha_for_freqs(3.0, f, c)
    second = D.alpha_for_freqs(3.0, f, c, isolated=True)
    np.testing.assert_allclose(first[:2], second[:2])
    np.testing.assert_allclose(second, [D.alpha_of(3.0), D.alpha_of(3.0), 10.0, 20.0, 50.0])
    np.testing.assert_allclose(D.alpha_for_freqs(3.0, f, c, "distance", isolated=True), D.alpha_of(3.0))


def test_guided_dp_ridge_avoids_spurious_faster_jump_between_points():
    """Guided DP keeps the smooth fundamental ridge even when a spurious faster peak dominates the mid-band."""
    f = np.geomspace(1.0, 10.0, 32)
    c = np.linspace(0.5, 3.0, 251)
    fund = 2.4 * f**-0.55
    spurious = np.full_like(f, 1.6)
    mid = (f > 3.5) & (f < 6.5)
    img = np.exp(-(((c - fund[:, None]) / 0.05) ** 2))
    img[mid] += 2.5 * np.exp(-(((c - spurious[mid, None]) / 0.05) ** 2))
    picks = reference.fj_picks(img, c, f, [[1.0, 2.4], [7.0, 2.4 * 7.0**-0.55]], None, [0.5, 3.0], smoothness=10.0)
    assert np.max(np.abs(picks / fund - 1)) < 0.02


def test_dp_group_arrivals_follows_slow_basin_past_window_edge():
    """When a slow-basin fundamental mode drops below (1 - group_window) * u_ref while a faster overtone sits
    inside the nominal window, continuous DP tracking follows the smooth fundamental ridge."""
    fs_t, nt = 50.0, 700
    dist = 4.0
    freqs = grid_freqs(2.0, 5.0)
    u_ref = np.full_like(freqs, 1.4)
    u_slow = 1.3 * np.exp(-0.18 * (freqs - 2.0))  # drops from 1.3 km/s to 0.76 km/s (< 0.7 * 1.4 = 0.98)
    u_fast = np.full_like(freqs, 1.55)
    t = np.arange(nt) / fs_t
    an = np.zeros((len(freqs), nt), dtype=np.complex128)
    for k, f in enumerate(freqs):
        t0, t1 = dist / u_slow[k], dist / u_fast[k]
        env0 = np.exp(-0.5 * ((t - t0) / 0.25) ** 2)
        env1 = 0.8 * np.exp(-0.5 * ((t - t1) / 0.25) ** 2)
        an[k] = (env0 + env1) * np.exp(2j * np.pi * f * t)
    alphas = np.full_like(freqs, 8.0)
    tg, fi, j_out = D.dp_group_arrivals(an, fs_t, dist, freqs, alphas, u_ref, np.ones(len(freqs), bool), 0.3)
    assert np.all(j_out > 0)
    assert np.median(np.abs((dist / tg) / u_slow - 1.0)) < 0.03
    assert np.allclose(fi, freqs, rtol=1e-2)


def test_anchor_outside_group_window_marked_cycle_ambiguous():
    """When DP group tracking follows a slow-basin arrival outside +-group_window of u_ref right at the start of a
    run, U is still accepted accurately while c is marked cycle_ambiguous rather than locking onto a wrong cycle."""
    freqs = grid_freqs(1.5, 4.5)
    slow_c = lambda f: 0.58 * C_TRUE(f)
    c_true = slow_c(freqs)
    u_true = reference.group_velocity(freqs, c_true)
    c_ref = C_TRUE(freqs)
    u_ref = reference.group_velocity(freqs, c_ref)
    dist = 4.0
    ccf = j0_correlations([dist], c=slow_c)[0]
    L = int(MAXLAG * FS)
    sym = ccf[L:]
    p = settings(max_jackknife_rel=None, min_wavelengths=1.0, group_min_wavelengths=2.0, group_window=0.3)
    res = D.measure_pair(sym, np.empty((0, sym.size)), dist, FS, freqs, c_ref, u_ref, p)
    oku = res["reason_u"] == 0
    assert oku.sum() >= 6
    assert np.median(np.abs(res["u"][oku] / u_true[oku] - 1.0)) < 0.03
    assert np.all(res["reason"] != 0)
    assert np.any((res["reason"] & D.REASONS["cycle_ambiguous"]) != 0)


def test_fj_zero_radial_aperture():
    k = np.linspace(1, 3, 5)
    assert np.array_equal(fj.fj_integral([1, 2], [1, 1], k), np.zeros(5))
    assert np.array_equal(fj.mfj_integral([1, 2], [1, 2], [0.0000001, 1], k), np.zeros(5))


def test_group_bank_batches_match_full_fft(monkeypatch):
    from lant.signal import analytic_bank

    rng = np.random.default_rng(34)
    sig = rng.normal(size=(7, 175))
    f, a = np.array([1.0, 2.0, 4.0]), np.array([5.0, 10.0, 20.0])
    monkeypatch.setattr(D, "GROUP_BANK_BYTES", 2 * len(f) * sig.shape[1] * 16)
    blocks = list(D._group_banks(sig, 20.0, f, a))
    assert [b[0] for b in blocks] == [0, 2, 4, 6]
    np.testing.assert_allclose(np.concatenate([b[1] for b in blocks]), analytic_bank(sig, 20.0, f, a[None, :]))


def test_unequal_delete_group_jackknife_matches_linear_mean():
    # Independent segments with group sizes 1, 2, 9 and 24.  For a weighted
    # mean the unequal-group variance estimator is unbiased in expectation.
    rng = np.random.default_rng(123)
    sizes = np.array([1, 2, 9, 24])
    sums = rng.standard_normal((4, 6000)) * np.sqrt(sizes[:, None])
    loo = (sums.sum(axis=0) - sums) / (sizes.sum() - sizes[:, None])
    mean = sums.sum(axis=0) / sizes.sum()
    got = D.jackknife_sigma(loo, mean, sizes / sizes.sum())
    assert abs(np.mean(got**2) * sizes.sum() - 1) < 0.05
    np.testing.assert_allclose(D.jackknife_sigma(loo, mean, np.full(4, 0.25)), D.jackknife_sigma(loo, mean))


def test_implied_group_velocity_ends_a_run_at_a_cycle_slip():
    f = np.geomspace(1.0, 8.0, 12)
    c = 2.0 * f**-0.2
    u = c / (1 + 0.2)  # U = c / (1 - d ln c / d ln f)
    c_slip = c.copy()
    c_slip[7:] *= 1.15  # a slip between the 7th and 8th frequency
    for cc, first in ((c, None), (c_slip, 6)):
        out = dict(c=cc.copy(), u=u.copy(), reason=np.zeros(f.size, np.int64))
        D.implied_u_check(out, f)
        bad = np.flatnonzero(out["reason"])
        assert (bad.size == 0) if first is None else (bad[0] == first and bad[-1] == f.size - 1)
