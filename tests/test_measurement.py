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


def settings(**kw):
    p = dict(
        alpha=5.0,
        group_window=0.3,
        snr_min=5.0,
        min_wavelengths=2.0,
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


def test_path_too_long_for_the_cycle_count_is_not_measured():
    dist = np.array([12.0])
    freqs = grid_freqs(4.0, 10.0)  # 12 km at >= 4 Hz is > 5 wavelengths everywhere
    r = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings())[0]
    assert not D.accepted(r["reason"], r["c"]).any()
    assert ((r["reason"] & D.REASONS["cycle_ambiguous"]) > 0).any()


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
    img = fj.image(j0_correlations(dist), dist, FS, freqs, c)
    picks = fj.pick(img, c, freqs)
    ok = np.isfinite(picks)
    assert ok.sum() >= 20 and np.abs(picks[ok] / C_TRUE(freqs[ok]) - 1).max() < 0.015
    r = np.linspace(0.05, 10, 400)
    k = np.linspace(0.5, 6, 1101)
    assert abs(k[np.argmax(fj.fj_integral(j0(3.0 * r), r, k))] - 3.0) < 0.02  # a single J0 peaks at its k


def test_fj_spectrum_of_the_pairs_up_to_fj_max_distance():
    from lant.config import defaults

    dist = np.linspace(0.5, 10.0, 30)
    ccf = j0_correlations(dist)
    freqs = grid_freqs(1.0, 10.0)
    cfg = defaults()
    cfg["data"]["velocity_range_kms"] = [1.0, 4.0]
    cfg["disp"]["fj_max_distance_km"] = 6.0
    ref = reference.build(cfg, ccf, dist, FS, freqs, log=lambda *a: None)
    near = dist <= 6.0
    assert np.array_equal(ref["fj_image"], fj.image(ccf[near], dist[near], FS, freqs, ref["fj_c"]))
    cfg["disp"]["fj_max_distance_km"] = 0.6  # one pair
    with pytest.raises(ValueError, match="leaves 1 pair"):
        reference.build(cfg, ccf, dist, FS, freqs, log=lambda *a: None)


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
    ridge traced from guide points on the slower one stays there (EGFAnalysisTimeFreq's search)."""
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


def test_rlowess_keeps_a_line_and_drops_an_outlier():
    """Local linear regression reproduces a line; the robust refits take an isolated outlier out, also at the end of
    a short band (11 frequencies)."""
    x = np.linspace(0.1, 1.2, 40)
    y = 3.0 - 0.8 * x
    assert np.allclose(fj.rlowess(x, y), y, atol=1e-9)
    short = y[:11].copy()
    short[0] *= 1.3
    assert abs(fj.rlowess(x[:11], short)[0] - y[0]) < 1e-6
    bad = y.copy()
    bad[20] *= 1.5
    out = fj.rlowess(x, bad)
    assert np.max(np.abs(np.delete(out - y, 20))) < 1e-6 and abs(out[20] - y[20]) < 1e-6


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
    out = reference.build(cfg, None, None, 50.0, freqs, log=msgs.append, fj_image=fake_img)
    assert out["fj_image"] is fake_img and any("reused from fj.h5" in m for m in msgs)


def test_dispersion_max_wavelengths_velocity_range_slope_and_outlier():
    from lant import disp_run

    # max_wavelengths rejects long paths at high f while keeping low f
    dist = np.array([6.0])
    freqs = grid_freqs(1.0, 10.0)
    r = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings(max_wavelengths=4.0))[0]
    ok = D.accepted(r["reason"], r["c"])
    assert ok.any()
    assert np.all(dist[0] * freqs[ok] / r["c"][ok] <= 4.0 + 1e-6)
    assert ((r["reason"] & D.REASONS["path_long"]) > 0).any()

    # velocity_range rejects values outside [vmin, vmax]
    r_v = measure(dist, j0_correlations(dist), freqs, C_TRUE(freqs), settings(velocity_range=[3.5, 4.5]))[0]
    assert not D.accepted(r_v["reason"], r_v["c"]).any()
    assert ((r_v["reason"] & D.REASONS["out_of_range"]) > 0).any()

    # slope_range catches a sudden jump
    c = np.full(8, 2.5)
    c[4] = 3.5
    f8 = grid_freqs(1.0, 2.0)[:8]
    reason = np.zeros(8, np.int32)
    D._check_slope(c, f8, [-1.5, 0.3], reason)
    assert (reason & D.REASONS["slope"]).any()

    # per-frequency outlier_mad rejects extreme pair at a single frequency and keeps contiguous run
    m = dict(
        c=np.full((12, 8), 2.5) + np.linspace(-0.05, 0.05, 12)[:, None],
        u=np.full((12, 8), 2.3) + np.linspace(-0.05, 0.05, 12)[:, None],
        snr=np.full((12, 8), 10.0),
        reason=np.zeros((12, 8), np.int32),
        reason_u=np.zeros((12, 8), np.int32),
    )
    m["c"][0, 6] = 3.8  # outlier near end
    ok_c = np.ones((12, 8), dtype=bool)
    ok_u = np.ones((12, 8), dtype=bool)
    ok_c2, _ = disp_run.reject_outliers(m, ok_c, ok_u, 3.0, 6)
    assert not ok_c2[0, 6] and (m["reason"][0, 6] & D.REASONS["outlier"]) > 0
    assert ok_c2[0, :6].sum() == 6 and not ok_c2[0, 7]


def test_dp_ridge_20t_snr_and_spatial_consistency():
    from lant import disp_run

    # 1. group_arrivals_dp stays on the continuous ridge despite a stronger competing peak at one frequency
    fs, nt = 50.0, 1500
    dist = 6.0
    freqs = grid_freqs(1.0, 3.0)[:8]
    u_ref = np.full(len(freqs), 2.5)
    t = np.arange(nt) / fs
    env = np.zeros((len(freqs), nt))
    an = np.zeros((len(freqs), nt), np.complex128)
    for k, f0 in enumerate(freqs):
        t_true = dist / 2.4
        env[k] = 1.0 * np.exp(-0.5 * ((t - t_true) / 0.12) ** 2)
        if k == 4:
            # Stronger competing fast-mode peak at 3.1 km/s
            env[k] += 1.4 * np.exp(-0.5 * ((t - dist / 3.1) / 0.12) ** 2)
        an[k] = env[k] * np.exp(1j * 2 * np.pi * f0 * t)
    tg, _, _ = D.group_arrivals_dp(env, an, fs, dist, freqs, u_ref, 0.35, np.arange(len(freqs)))
    assert np.allclose(dist / tg, 2.4, atol=0.05)

    # 2. Trailing background SNR window: invariant to doubling maxlag with stationary background noise,
    #    unaffected by a localized coda burst right after t_end, and group_min_wavelengths=3 rejects U between 2 and 3 lam
    ccf20 = j0_correlations(np.array([4.0]))  # uses MAXLAG=14s
    pos, neg = branches(ccf20, FS, MAXLAG)
    sym_clean = 0.5 * (pos + neg)[0]
    nt_s = sym_clean.size
    f_snr = grid_freqs(1.5, 5.0)
    t40 = np.arange(2 * nt_s) / FS
    bg40 = sum(5e-3 * np.cos(2 * np.pi * f0 * t40 + 0.3 * k) for k, f0 in enumerate(f_snr))
    sym20 = sym_clean + bg40[:nt_s]
    # Add a localized high-frequency scattered coda burst right after the 5 Hz surface-wave window (~2.5-4.5 s)
    t20 = np.arange(nt_s) / FS
    coda = 0.05 * np.exp(-0.5 * ((t20 - 3.5) / 0.35) ** 2) * np.cos(2 * np.pi * 4.5 * t20)
    sym20_coda = sym20 + coda
    sym40 = np.r_[sym_clean, np.zeros_like(sym_clean)] + bg40
    p_snr = settings(group_min_wavelengths=3.0)
    r20 = D.measure_pair(sym20, np.zeros((0, sym20.size)), 4.0, FS, f_snr, C_TRUE(f_snr), reference.group_velocity(f_snr, C_TRUE(f_snr)), p_snr)
    r20_coda = D.measure_pair(sym20_coda, np.zeros((0, sym20.size)), 4.0, FS, f_snr, C_TRUE(f_snr), reference.group_velocity(f_snr, C_TRUE(f_snr)), p_snr)
    r40 = D.measure_pair(sym40, np.zeros((0, sym40.size)), 4.0, FS, f_snr, C_TRUE(f_snr), reference.group_velocity(f_snr, C_TRUE(f_snr)), p_snr)
    ok20 = D.accepted(r20["reason"], r20["c"])
    assert ok20.any() and np.allclose(r20["snr"][ok20], r40["snr"][ok20], rtol=0.35)
    assert np.allclose(r20_coda["snr"][ok20], r20["snr"][ok20], rtol=0.05)
    # Between 2 and 3 wavelengths (at 2.0 Hz, lam~1.48 km -> 4.0 km ~ 2.7 lam): c accepted, U rejected as path_short
    assert ok20[0] and (r20["reason_u"][0] & D.REASONS["path_short"]) > 0

    # 3. reject_spatial drops a cycle-jumped pair among overlapping paths while keeping a consistent anomalous cluster
    n_pairs = 12
    f_sp = grid_freqs(1.5, 4.0)[:8]
    # 6 overlapping paths around (0,0)-(5km,0) with c=2.5, except pair 0 has a cycle jump at f_sp[6:]
    # 6 overlapping paths around (0,3.3km)-(5km,3.3km) with genuinely slow c=1.9 (all 6 agree!)
    off = np.linspace(0, 0.005, 6)
    stag = np.array([0.0, 0.0015] * 3)
    lon1 = np.r_[off, off]
    lat1 = np.r_[30.0 + stag, 30.03 + stag]
    lon2 = np.r_[0.05 + off, 0.05 + off]
    lat2 = np.r_[30.0 + stag, 30.03 + stag]
    coords = dict(lon1=lon1, lat1=lat1, lon2=lon2, lat2=lat2)
    dist_sp = np.full(n_pairs, 5.0)
    m = dict(
        c=np.vstack([np.full((6, 8), 2.5), np.full((6, 8), 1.9)]),
        u=np.vstack([np.full((6, 8), 2.3), np.full((6, 8), 1.8)]),
        snr=np.full((n_pairs, 8), 10.0),
        reason=np.zeros((n_pairs, 8), np.int32),
        reason_u=np.zeros((n_pairs, 8), np.int32),
    )
    m["c"][2, 6:] = 2.0  # cycle-jumped outlier at high freq (middle of cluster: 5 neighbors within 2 x spacing)
    ok_c = np.ones((n_pairs, 8), dtype=bool)
    ok_u = np.ones((n_pairs, 8), dtype=bool)
    ok_c2, _ = disp_run.reject_spatial(m, ok_c, ok_u, f_sp, coords, dist_sp, 0.3, 3.0, 6)
    assert not ok_c2[2, 6] and (m["reason"][2, 6] & D.REASONS["spatial"]) > 0
    assert ok_c2[6:, :].all()  # consistent slow cluster preserved!
