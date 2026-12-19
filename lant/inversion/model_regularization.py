"""Regularization of the 3-D inversion: smoothing and damping of relative velocity perturbation (m - m0) / m0.

Each iteration solves for the update dv (km/s) of the current model m (rays and kernels in m), with penalties acting
on the relative perturbation u = (m - m0) / m0 of the model itself ("jumping", Shaw & Orcutt 1985; Constable et al.
1987):

    min  (1/W2) ||W ((G dv - r) / t_obs)||^2
       + (w^2/n) (||D_h (u + du)||^2 + z_ratio^2 ||D_z (u + du)||^2)
       + (d^2/n) ||B (u + du)||^2

where du = dv / m0, W2 = sum(W^2), w is the dimensionless smoothing weight, z_ratio scales vertical smoothing
relative to horizontal, and d is the damping towards the starting model m0. D_h takes horizontal first differences
times (lambda / 3) / h, lambda the median wavelength of the data and h the grid spacing: the change of the perturbation
over a third of a wavelength, so that a smooth model costs the same on any grid (the discrete form of the gradient
of Constable et al. 1987); B is diagonal. Both use the square root of the node's depth support divided by the median inverted interval,
capped at one. D_z penalizes changes in vertical slope, with reflecting boundaries on the inverted interval.
"""

import numpy as np

from .project import KM_PER_DEG

F = np.float32
VERTICAL_RATIO = 0.5


def depth_weights(depths):
    """Square-root weights for horizontal differences and damping."""
    intervals = np.diff(np.asarray(depths, np.float64))
    if intervals.size == 1:
        return np.ones(1)
    widths = 0.5 * (intervals + np.r_[0, intervals[:-1]])
    return np.sqrt(np.minimum(widths / np.median(intervals[:-1]), 1.0))


def _vertical_stencils(depths):
    """Nonuniform second differences, with half-cell weights at the reflecting endpoints."""
    dz = np.diff(np.asarray(depths[:-1], np.float64))
    reference = np.median(dz)
    above, below = dz[:-1], dz[1:]
    # The middle residual is twice the difference between the node and the straight line through its neighbours.
    centre = np.column_stack((2.0 * below / (above + below), -2.0 * np.ones_like(above), 2.0 * above / (above + below)))
    centre *= np.sqrt(reference / np.minimum(above, below))[:, None]
    boundary = np.sqrt(2.0 * reference / dz[[0, -1]])[:, None] * np.array([1.0, -1.0])
    return centre, boundary


def smoothing_scale(project):
    """(median wavelength of the travel times / 3) / grid spacing: the horizontal first differences of neighbouring
    nodes grow with their spacing; times this, they are the change over a third of a wavelength."""
    c, m = project.control, project.measurements
    period = np.zeros(m.observed.size)
    for (k, s, _), (_, _, row) in m.receivers.items():
        period[int(row)] = c.periods_all[m.period[k, s] - 1]
    used = period > 0  # the rows the data file assigned to a source line
    wavelength = np.asarray(m.distance, np.float64)[used] / np.asarray(m.observed, np.float64)[used] * period[used]
    return float(np.median(wavelength) / 3 / (float(c.dvxd) * KM_PER_DEG))


def smoothing_operator(nvx, nvz, nzu, z_ratio=1.0, *, depths=None, h_scale=1.0):
    """Horizontal first differences (times h_scale, smoothing_scale) and vertical slope changes in sparse row form."""
    node = np.arange(nzu * nvz * nvx).reshape(nzu, nvz, nvx)
    pair = np.array([1.0, -1.0])
    horizontal = h_scale * (np.ones(nzu) if depths is None else depth_weights(depths))
    horizontal_weights = horizontal[:, None, None, None] * pair
    stencils = [
        (np.stack((node[:, :, :-1], node[:, :, 1:]), axis=-1), horizontal_weights),
        (np.stack((node[:, :-1, :], node[:, 1:, :]), axis=-1), horizontal_weights),
    ]
    if depths is None:
        stencils.append((np.stack((node[:-1], node[1:]), axis=-1), z_ratio * pair))
    elif nzu > 1:
        centre, boundary = _vertical_stencils(depths)
        stencils.extend(
            [
                (np.stack((node[:-2], node[1:-1], node[2:]), axis=-1), z_ratio * centre[:, None, None, :]),
                (np.stack((node[[0, -2]], node[[1, -1]]), axis=-1), z_ratio * boundary[:, None, None, :]),
            ]
        )

    rows, cols, vals = [], [], []
    first = 0
    for indices, stencil in stencils:
        size = indices.shape[-1]
        count = indices.size // size
        rows.append(np.repeat(np.arange(first, first + count), size))
        cols.append(indices.ravel())
        vals.append(np.broadcast_to(stencil, indices.shape).astype(F).ravel())
        first += count
    return np.concatenate(rows), np.concatenate(cols), np.concatenate(vals), first


class Regularization:
    """Relative-perturbation smoothing and damping for one 3-D inversion."""

    def __init__(self, nvx, nvz, nzu, m0, weight, damping=0.0, z_ratio=VERTICAL_RATIO, *, depths=None, h_scale=1.0):
        self.n = nvx * nvz * nzu
        self.s_rows, self.s_cols, self.s_vals, self.n_smooth = smoothing_operator(
            nvx, nvz, nzu, z_ratio=z_ratio, depths=depths, h_scale=h_scale
        )
        self.m0 = np.asarray(m0, np.float64).ravel()
        self.inv_m0 = 1.0 / np.maximum(self.m0, 1e-6)
        self.weight = float(weight)
        self.damping = float(damping)
        self.damping_weights = 1.0 if depths is None else np.repeat(depth_weights(depths), nvx * nvz)
        self.per_node = 1.0 / np.sqrt(self.n)

    def rows(self, m, first_row):
        """Smoothing (and damping) rows below the data rows: (rows, cols, values, rhs) for the update of model m."""
        u = (np.asarray(m, np.float64).ravel() - self.m0) * self.inv_m0
        w = self.weight * self.per_node
        if self.n_smooth > 0:
            du = np.zeros(self.n_smooth)
            np.add.at(du, self.s_rows, self.s_vals.astype(np.float64) * u[self.s_cols])
            rows = first_row + self.s_rows
            cols = self.s_cols
            vals = (self.s_vals.astype(np.float64) * w * self.inv_m0[self.s_cols]).astype(F)
            rhs = (-w * du).astype(F)
        else:
            rows = np.zeros(0, np.int64)
            cols = np.zeros(0, np.int64)
            vals = np.zeros(0, F)
            rhs = np.zeros(0, F)
        if self.damping > 0:
            d = self.damping * self.per_node * self.damping_weights
            node = np.arange(self.n, dtype=np.int64)
            rows = np.r_[rows, first_row + self.n_smooth + node]
            cols = np.r_[cols, node]
            vals = np.r_[vals, (d * self.inv_m0).astype(F)]
            rhs = np.r_[rhs, (-d * u).astype(F)]
        return rows, cols, vals, rhs

    def row_count(self):
        return self.n_smooth + (self.n if self.damping > 0 else 0)
