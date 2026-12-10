"""Ray tracing and Frechet weights of the DSurfTomo-compatible forward (rpaths)."""

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import dsurf_bspline as bs  # noqa: E402
from lant.inversion import dsurf_rays as rays  # noqa: E402
from lant.inversion import dsurf_source as src  # noqa: E402

F = np.float32
EARTH = F(6371)
VELOCITY = 2.0


def ray_weights(fx, fz, nvz=8, nvx=7, source=(13.37, 20.81), field=lambda t: t):
    velv = np.full((nvz + 2, nvx + 2), VELOCITY, F)
    veln = bs.gridder(F, velv, 8, 8)
    gox, goz = F(np.radians(60.0)), F(np.radians(100.0))
    dvx = dvz = F(np.radians(0.01))
    dnx, dnz = dvx / F(8), dvz / F(8)
    sx, sz = gox + F(source[0]) * dnx, goz + F(source[1]) * dnz
    status, ttn, ttnr, nstsr, goxr, gozr, dnxr, dnzr = src.source_fields(
        F, sx, sz, velv, veln, gox, goz, dvx, dvz, EARTH, 8, 8, 8, 8
    )
    rx, rz = gox + F(fx) * dnx, goz + F(fz) * dnz
    fdm = np.ones((nvz + 3, nvx + 3), F)[: nvz + 2, : nvx + 2]  # a guard row and column after the array
    status = rays.rpaths(
        F,
        sx,
        sz,
        rx,
        rz,
        fdm,
        field(ttn),
        veln,
        gox,
        goz,
        dnx,
        dnz,
        dvx,
        dvz,
        8,
        8,
        EARTH,
        ttnr,
        nstsr,
        goxr,
        gozr,
        dnxr,
        dnzr,
    )
    d = 6371 * np.hypot(float(sx) - float(rx), (float(sz) - float(rz)) * np.sin(float(rx)))
    dpl = 0.5 * min(float(dnx) * 6371, float(dnz) * 6371 * np.sin(float(gox + 48 * dnx)))
    return status, fdm, d, dpl


def straight_ray_weights(rx, rz, sx, sz, gox, goz, dvx, dvz, shape, n=4000):
    """-integral of B-spline weights ds / v^2 along the straight path receiver -> source (the exact Frechet row of
    a uniform model)."""
    ref = np.zeros(shape)
    xs, zs = np.linspace(float(rx), float(sx), n + 1), np.linspace(float(rz), float(sz), n + 1)
    xm, zm = 0.5 * (xs[1:] + xs[:-1]), 0.5 * (zs[1:] + zs[:-1])
    ds = 6371 * np.hypot(np.diff(xs), np.diff(zs) * np.sin(xm))
    a, b = np.zeros(4), np.zeros(4)
    for x, z, d in zip(xm, zm, ds):
        ivx, ivz = int((x - float(gox)) / float(dvx)) + 1, int((z - float(goz)) / float(dvz)) + 1
        bs.basis(np.float64, (x - float(gox) - (ivx - 1) * float(dvx)) / float(dvx), a)
        bs.basis(np.float64, (z - float(goz) - (ivz - 1) * float(dvz)) / float(dvz), b)
        ref[ivz - 1 : ivz + 3, ivx - 1 : ivx + 3] -= d / VELOCITY**2 * np.outer(b, a)
    return ref


@pytest.mark.parametrize("fx, fz", [(41.3, 52.7), (5.5, 50.1)])
def test_ray_weights_are_the_straight_path_of_a_uniform_model(fx, fz):
    # Uniform velocity: the ray is the straight path to the source, closing segment included, and every step split
    # at a B-spline cell face weights the vertices of its own cell.
    status, fdm, d, dpl = ray_weights(fx, fz)
    assert status == 0
    assert abs(-float(fdm.sum()) * VELOCITY**2 - d) < 0.002 * d
    gox, goz = F(np.radians(60.0)), F(np.radians(100.0))
    dvx = F(np.radians(0.01))
    dnx = dvx / F(8)
    ref = straight_ray_weights(
        gox + F(fx) * dnx, goz + F(fz) * dnx, gox + F(13.37) * dnx, goz + F(20.81) * dnx, gox, goz, dvx, dvx, fdm.shape
    )
    assert np.abs(fdm - ref).max() < 0.02 * np.abs(ref).max()


def test_receiver_near_source_integrates_the_straight_segment():
    status, fdm, d, dpl = ray_weights(13.9, 21.1)
    assert status == 0 and d < 2 * dpl
    assert abs(-float(fdm.sum()) * VELOCITY**2 - d) < 0.002 * d


def test_receiver_on_last_node_is_outside():
    status, fdm, d, dpl = ray_weights(48.0, 10.0)
    assert status == rays.RECEIVER_OUTSIDE


def test_source_next_to_the_last_node_stays_inside_the_weights():
    # The source half a propagation node from the last one (nnx - 1 = 48 steps): the closing segment's cells are
    # clamped as the ray's, nothing is written past the (nvz + 2, nvx + 2) weights (the guard row and column of the
    # parent array stay 1), and the length is integrated.  (Closer than about 0.1 node the inherited ray steps meet a
    # zero time gradient; lant's grids keep the stations 3 control cells inside.)
    for receiver in ((30.2, 22.5), (46.0, 40.0)):
        status, fdm, d, dpl = ray_weights(*receiver, source=(47.5, 20.81))
        assert status == 0
        assert np.all(fdm.base[-1, :] == 1) and np.all(fdm.base[:, -1] == 1)
        assert abs(-float(fdm.sum()) * VELOCITY**2 - d) < 0.05 * d


def test_a_ray_that_does_not_reach_the_source_is_an_error():
    """A ray that runs its nnx x nnz steps without reaching the source returned success with a partial path; here a
    field reversed in sign leads the ray away from the source, to the edge of the grid."""
    status = ray_weights(30.0, 40.0, field=lambda t: -t)[0]
    assert status == rays.NOT_REACHED
    assert ray_weights(30.0, 40.0)[0] == 0
