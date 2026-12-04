"""Row assembly of the DSurfTomo-compatible sensitivity matrix."""

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import dsurf_rows as rows  # noqa: E402


def test_cutoffs_order_and_double_products():
    nz, ny, nx = 3, 4, 5
    nvz, nvx = ny - 2, nx - 2
    fdm = np.zeros((2, nvz + 2, nvx + 2), np.float32)
    fdm[0, 1, 2] = -0.5
    fdm[0, 2, 1] = 5e-5  # below ftol: the vertex is skipped
    fdm[0, 0, 1] = -1.0  # outer frame vertex: never a parameter
    fdm[1, 2, 3] = 2e-4
    sen_vs = np.full((1, ny, nx, nz), 0.3)
    sen_vs[..., 1] = 1e-5  # second depth: |row| below ftol after assembly
    g = rows.assemble(fdm, np.array([0, 0]), sen_vs)
    value = np.float32(0.3 * np.float64(np.float32(-0.5)))
    column = (1 - 1) * nvx + (2 - 1)  # jj = 1, kk = 2
    assert g.dtype == np.float32 and g.shape == (2, (nz - 1) * nvz * nvx)
    assert g[0].indices.tolist() == [column] and g[0, column] == value
    # Row 1: 2e-4 * 0.3 is below ftol for every depth.
    assert g[1].nnz == 0
