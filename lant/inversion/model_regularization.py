"""Regularization of the 3-D inversion: 1st-order differences on relative velocity perturbation (m - m0) / m0.

Each iteration solves for the update dv (km/s) of the current model m (rays and kernels in m), with penalties acting
on the relative perturbation u = (m - m0) / m0 of the model itself ("jumping", Shaw & Orcutt 1985; Constable et al.
1987):

    min  (1/W2) ||W ((G dv - r) / t_obs)||^2
       + (w^2/n) (||D_h (u + du)||^2 + z_ratio^2 ||D_z (u + du)||^2)
       + (d^2/n) ||B (u + du)||^2

where du = dv / m0, W2 = sum(W^2), D_h and D_z are the horizontal and vertical 1st-order difference operators
(adjacent node pairs), w is the dimensionless smoothing weight, z_ratio scales vertical smoothing relative to
horizontal, and d is the damping towards the starting model m0. In the inversion D_h and the diagonal B use the
square root of the normalized depth support of each node. D_z uses the square root of mean vertical interval
divided by the edge interval, as in integrating a squared first derivative of a linear interpolant.
"""

import numpy as np

F = np.float32
VERTICAL_RATIO = 0.5


def depth_weights(depths):
    """Square roots of the normalized depth supports of the linear basis functions above the half-space."""
    intervals = np.diff(np.asarray(depths, np.float64))
    widths = 0.5 * (intervals + np.r_[0, intervals[:-1]])
    return np.sqrt(widths / widths.mean())


def gradient_edges(nvx, nvz, nzu, z_ratio=1.0, *, depths=None):
    """Depth-weighted first differences of adjacent node values -> (rows, cols, vals, n_edges)."""
    horizontal = np.ones(nzu) if depths is None else depth_weights(depths)
    vertical = np.full(nzu, float(z_ratio))
    if depths is not None and nzu > 1:
        # The fixed half-space does not form a regularized edge with the last inverted node.
        dz = np.diff(np.asarray(depths[:-1], np.float64))
        vertical[:-1] *= np.sqrt(dz.mean() / dz)
    k, j, i = np.meshgrid(np.arange(nzu), np.arange(nvz), np.arange(nvx), indexing="ij")
    k, j, i = k.ravel(), j.ravel(), i.ravel()
    node = k * nvz * nvx + j * nvx + i
    rows, cols, vals = [], [], []
    edge_row = 0
    for has, step, ew in (
        (i < nvx - 1, 1, horizontal),
        (j < nvz - 1, nvx, horizontal),
        (k < nzu - 1, nvz * nvx, vertical),
    ):
        a = node[has]
        m = a.size
        if m == 0:
            continue
        r = np.arange(edge_row, edge_row + m, dtype=np.int64)
        rows.extend([r, r])
        cols.extend([a, a + step])
        edge_weight = ew[k[has]].astype(F)
        vals.extend([edge_weight, -edge_weight])
        edge_row += m
    if edge_row == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, F), 0
    rows, cols, vals = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    order = np.lexsort((cols, rows))
    return rows[order], cols[order], vals[order], edge_row


class Regularization:
    """1st-order relative-perturbation smoothing and damping for one 3-D inversion."""

    def __init__(self, nvx, nvz, nzu, m0, weight, damping=0.0, z_ratio=VERTICAL_RATIO, *, depths=None):
        self.n = nvx * nvz * nzu
        self.g_rows, self.g_cols, self.g_vals, self.n_edges = gradient_edges(
            nvx, nvz, nzu, z_ratio=z_ratio, depths=depths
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
        if self.n_edges > 0:
            du = np.zeros(self.n_edges)
            np.add.at(du, self.g_rows, self.g_vals.astype(np.float64) * u[self.g_cols])
            rows = first_row + self.g_rows
            cols = self.g_cols
            vals = (self.g_vals.astype(np.float64) * w * self.inv_m0[self.g_cols]).astype(F)
            rhs = (-w * du).astype(F)
        else:
            rows = np.zeros(0, np.int64)
            cols = np.zeros(0, np.int64)
            vals = np.zeros(0, F)
            rhs = np.zeros(0, F)
        if self.damping > 0:
            d = self.damping * self.per_node * self.damping_weights
            node = np.arange(self.n, dtype=np.int64)
            rows = np.r_[rows, first_row + self.n_edges + node]
            cols = np.r_[cols, node]
            vals = np.r_[vals, (d * self.inv_m0).astype(F)]
            rhs = np.r_[rhs, (-d * u).astype(F)]
        return rows, cols, vals, rhs

    def row_count(self):
        return self.n_edges + (self.n if self.damping > 0 else 0)
