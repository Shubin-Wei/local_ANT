"""surfdisp96 of DSurfTomo, phase (igr = 0) and group (igr = 1) velocities, bit for bit against the original Fortran.

tests/data/native_surfdisp96.npz: 40 random layer models (3-59 layers, some with low-velocity layers, Brocher Vp and
density) and 35 periods of 0.05-3 s, run through DSurfTomo's surfdisp96.f compiled with its Makefile flags
(gfortran -O -ffixed-line-length-none -ffloat-store -fbounds-check -m64 -mcmodel=medium) by a driver that calls
surfdisp96(thkm, vpm, vsm, rhom, nlayer, 1, 2, 1, igr, kmax, t, cg): phase, group with its root-search step
ddc0 = 0.005; phase_fine, group_fine with ddc0 = 0.0005, the step lant takes.
"""

import os

import numpy as np

from lant.inversion import dsurf_disp96 as D

DATA = os.path.join(os.path.dirname(__file__), "data", "native_surfdisp96.npz")


def test_phase_and_group_velocities_equal_the_fortran():
    z = np.load(DATA)
    t = z["periods"]
    for i, n in enumerate(z["nlayer"]):
        vs = z["vs"][i, :n]
        for step, fine in ((D._DC, ""), (D._DC_FINE, "_fine")):  # DSurfTomo's step and lant's
            for igr, key in ((0, "phase"), (1, "group")):
                cg = np.zeros(len(t))
                D.surfdisp96(z["thk"][i, :n], z["vp"][i, :n], vs, z["rho"][i, :n], int(n), t, cg, igr, step)
                assert np.array_equal(cg, z[key + fine][i]), (i, key + fine)


def test_the_fine_step_finds_the_fundamental_mode_under_a_low_velocity_layer():
    """A column of a real inversion: with DSurfTomo's step the search jumps to a higher mode at 0.105 s and finds no
    root from 0.25 s on; with the fine step the curve is the smooth fundamental mode."""
    z = np.array([0, 0.054, 0.11, 0.16, 0.21, 0.26, 0.33, 0.41, 0.51, 0.64, 0.8, 1.0, 1.2], np.float32)
    vs = np.array(
        [2.803, 2.705, 2.607, 2.538, 2.494, 2.475, 2.507, 2.565, 2.614, 2.576, 2.42, 2.249, 2.597], np.float32
    )
    t = np.array([0.08839, 0.105112, 0.125, 0.148651, 0.176777, 0.210224, 0.25, 0.297302, 0.353553, 0.420448, 0.5])
    c = D.column_phase(z, vs, np.float32(3), t)
    assert np.all(c > 0) and np.all(np.abs(np.diff(c)) < 0.03)


def test_a_steep_increase_with_depth_gives_the_fundamental_mode():
    """A column of a synthetic inversion, Vs increasing with depth from 0.47 to 2.98 km/s: at 0.25 s the fundamental
    and the first higher mode are 0.002 km/s apart, and DSurfTomo's step 0.005 lands on the second higher mode,
    2.37 km/s, then finds no root from 0.5 s on (one perturbed copy needs a step below 0.0005 km/s).  lant's step gives
    the velocities of a still finer step, also for a band ending before 0.5 s (no missed root that would show the
    jump), and finite kernels that are positive at every node above the half-space."""
    z = np.array([0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.15, 0.19, 0.24, 0.3, 0.38, 0.47, 0.59, 0.74], np.float32)
    vs = np.array(
        [0.474, 0.532, 0.713, 0.927, 1.133, 1.313, 1.469, 1.654, 1.848, 2.033, 2.203, 2.381, 2.552, 2.759, 2.984],
        np.float32,
    )
    t = np.geomspace(0.0884, 0.841, 14)
    c = D.column_phase(z, vs, np.float32(3), t)
    vp, rho = D.brocher(vs)
    rmax, thk, rvp, rvs, rrho = D.refine(np.float32(3), z, vp, vs, rho)
    finer = np.zeros(t.size)
    D.surfdisp96(thk, rvp, rvs, rrho, rmax, t, finer, 0, np.float64(0.0001))
    assert np.all(c > 0) and np.allclose(c, finer, rtol=1e-4)
    short = D.column_phase(z, vs, np.float32(3), t[:10])  # up to 0.42 s
    assert np.allclose(short, finer[:10], rtol=1e-4) and short[6] < 1.31  # 1.2996 km/s at 0.25 s, not 2.3656
    sen = np.zeros((t.size, z.size))
    ck = D.column_kernel(z, vs, np.float32(3), t, z.size - 1, sen)
    assert np.allclose(ck, c, rtol=1e-5) and np.all(np.isfinite(sen)) and sen[:, :-1].min() > -0.2 and sen.max() < 1.5


def test_a_model_of_more_layers_than_nl_is_refused():
    """refine wrote past its arrays of NL = 200 layers (Numba has no bounds check) for many or very close nodes."""
    import pytest

    vs = np.linspace(1.0, 3.0, 60).astype(np.float32)  # 60 nodes x 4 sublayers
    vp, rho = D.brocher(vs)
    with pytest.raises(ValueError, match="more than 200 layers"):
        D.refine(np.float32(3), np.linspace(0, 2, 60).astype(np.float32), vp, vs, rho)
    z = np.array([0, 0.00001, 0.5, 1.0], np.float32)  # two nodes 1 cm apart: 34 sublayers between them, fine
    v4 = np.array([1.0, 1.1, 2.0, 3.0], np.float32)
    p4, r4 = D.brocher(v4)
    assert D.refine(np.float32(3), z, p4, v4, r4)[0] < 200
