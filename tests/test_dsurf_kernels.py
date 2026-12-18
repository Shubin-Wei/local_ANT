"""DSurfTomo depth kernels against the native depthkernel (tests/data/native_depthkernel.npz, made
with the unmodified Fortran objects), and only the work CalSurfG reads."""

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import dsurf_kernels as K  # noqa: E402

REF = np.load(Path(__file__).parent / "data" / "native_depthkernel.npz")


def _native_total():
    """dc/dVs + dc/dVp dVp/dVs + dc/drho drho/dVs of the stored native partials, with CalSurfG's coefficients (its
    shallow branch: the Brocher relation the model is built with)."""
    v = np.transpose(REF["vs"].astype(np.float64), (1, 2, 0))[None]  # (1, ny, nx, nz)
    coe_a = 2.0947 - 0.8206 * 2 * v + 0.2683 * 3 * v**2 - 0.0251 * 4 * v**3
    vp = 0.9409 + 2.0947 * v - 0.8206 * v**2 + 0.2683 * v**3 - 0.0251 * v**4
    coe_rho = coe_a * (1.6612 - 0.4721 * 2 * vp + 0.0671 * 3 * vp**2 - 0.0043 * 4 * vp**3 + 0.000106 * 5 * vp**4)
    return REF["sen_vs"] + REF["sen_vp"] * coe_a + REF["sen_rho"] * coe_rho


def test_native_phase_and_its_kernel_combination():
    """Phase velocities as native depthkernel (root-search step 0.005 km/s) to the precision of that step (lant's step
    is 0.0005, surfdisp96 bit for bit with it in test_surfdisp96_group); the derivative along the Brocher relation
    equals the native combination of the three partials to the finite-difference error (at most 0.1 % of the largest
    value of each period; measured 0.008-0.03 %)."""
    k = K.depth_kernels(REF["depths"], REF["vs"], REF["periods"], REF["minthk"], workers=2, interior_only=False)
    np.testing.assert_allclose(k.phase, REF["phase"], rtol=1e-5)
    native = _native_total()
    for p in range(native.shape[0]):
        assert np.abs(k.vs[p] - native[p]).max() <= 1e-3 * np.abs(native[p]).max()


def test_interior_only_skips_unused_partials():
    args = (REF["depths"], REF["vs"], REF["periods"], REF["minthk"])
    full = K.depth_kernels(*args, interior_only=False)
    used = K.depth_kernels(*args)
    np.testing.assert_array_equal(used.phase, full.phase)
    np.testing.assert_array_equal(used.vs[:, 1:-1, 1:-1, :-1], full.vs[:, 1:-1, 1:-1, :-1])
    assert not used.vs[:, 0].any() and not used.vs[..., -1].any()
    np.testing.assert_array_equal(K.phase_velocities(*args, workers=2), full.phase)


def test_identical_columns_are_solved_once_with_the_same_numbers():
    vs = np.repeat(REF["vs"][:, :1, :1], 3, axis=1).repeat(4, axis=2)  # every column the same
    k = K.depth_kernels(REF["depths"], vs, REF["periods"], REF["minthk"], interior_only=False)
    one = K.depth_kernels(REF["depths"], REF["vs"][:, :1, :1], REF["periods"], REF["minthk"], interior_only=False)
    np.testing.assert_array_equal(k.phase, np.broadcast_to(one.phase, k.phase.shape))
    np.testing.assert_array_equal(k.vs, np.broadcast_to(one.vs, k.vs.shape))


@pytest.mark.parametrize("igr,tol,vp_vs", [(0, 1e-3, 0.0), (1, 1e-2, 0.0), (0, 1e-3, 1.8), (1, 1e-2, 1.8)])
def test_analytical_kernels_match_finite_difference(igr, tol, vp_vs):
    """Analytical sregn96 / Rodi kernels match finite-difference _kernel_with_step on smooth, layered, and LVZ
    profiles for both phase (igr=0) and group (igr=1) velocities."""
    from lant.inversion import dsurf_disp96 as D
    from lant.inversion.dsurf_sregn import column_kernel_analytical

    z = np.array([0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.30], np.float32)
    t = np.array([0.1, 1.0 / 7.5, 0.2, 0.25, 1.0 / 3.0], np.float64)
    profiles = [
        np.array([0.8, 0.9, 1.02, 1.16, 1.30, 1.42, 1.65, 1.85, 2.30], np.float32),
        np.array([0.9, 0.9, 0.9, 1.4, 1.4, 1.4, 1.4, 2.0, 2.0], np.float32),
        np.array([1.0, 0.95, 0.75, 0.85, 1.2, 1.4, 1.65, 1.9, 2.2], np.float32),
    ]
    for vs in profiles:
        vp, rho = D.materials(vs, vp_vs)
        s_fd = np.zeros((len(t), len(z)))
        cg_fd = np.zeros(len(t))
        D._kernel_with_step(z, vs, vp, rho, np.float32(3), t, len(z) - 1, s_fd, igr, D._DC_FINE, cg_fd, vp_vs)

        s_an = np.zeros((len(t), len(z)))
        cg_an, ok = column_kernel_analytical(z, vs, np.float32(3), t, len(z) - 1, s_an, igr, vp_vs)
        assert ok
        np.testing.assert_allclose(cg_an, cg_fd, rtol=1e-6)
        assert np.abs(s_an - s_fd).max() <= tol * np.abs(s_fd).max()


def test_a_constant_vp_vs_changes_vp_only():
    from lant.inversion import dsurf_disp96 as D

    vs = np.array([0.35, 0.8, 2.0], np.float32)
    vp_b, rho_b = D.brocher(vs)
    vp, rho = D.materials(vs, 1.8)
    np.testing.assert_array_equal(vp, vs * np.float32(1.8))
    np.testing.assert_array_equal(rho, rho_b)
    assert np.array_equal(D.materials(vs, 0.0)[0], vp_b)
    z = np.array([0.0, 0.1, 0.3], np.float32)
    t = np.array([0.1, 0.2, 0.5])
    # Brocher's Vp/Vs is 4.5 at 0.35 km/s: a dry (1.8) shallow layer is slower
    assert np.all(D.column_phase(z, vs, np.float32(3), t, 0, 1.8) < D.column_phase(z, vs, np.float32(3), t))


@pytest.mark.parametrize("igr", [0, 1])
def test_partials_of_a_wave_guided_in_a_strong_low_velocity_channel(igr):
    """At 0.05-0.067 s the fundamental mode of this model travels in the 0.6 km/s channel under 1.8 km/s; the
    analytical partials came out wrong there (finite, so they were used): column_kernel must match the finite
    differences, which agree with perturbing a node and solving again."""
    from lant.inversion import dsurf_disp96 as D

    z = np.array([0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0], np.float32)
    vs = np.array([1.2, 1.5, 1.8, 0.6, 0.6, 0.6, 2.0, 2.3, 2.5, 2.7, 2.9], np.float32)
    t = np.array([0.05, 1 / 15, 0.2])
    vp, rho = D.brocher(vs)
    s_fd = np.zeros((len(t), len(z)))
    D._kernel_with_step(z, vs, vp, rho, np.float32(3), t, len(z) - 1, s_fd, igr, D._DC_FINE, np.zeros(len(t)))
    s = np.zeros((len(t), len(z)))
    D.column_kernel(z, vs, np.float32(3), t, len(z) - 1, s, igr)
    assert np.abs(s - s_fd).max() <= 0.03 * np.abs(s_fd).max()
