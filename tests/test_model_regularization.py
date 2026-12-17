"""Regularization of the 3-D inversion: 1st-order differences on relative velocity perturbation (m - m0) / m0."""

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import model_regularization  # noqa: E402


def test_gradient_edges_cover_adjacent_pairs():
    rows, cols, vals, n_edges = model_regularization.gradient_edges(3, 4, 2, z_ratio=0.5)
    n = 3 * 4 * 2
    # 2*4*2 (x) + 3*3*2 (y) + 3*4*1 (z) = 16 + 18 + 12 = 46 edges
    assert n_edges == 46
    D = np.zeros((n_edges, n))
    np.add.at(D, (rows, cols), vals)
    assert np.allclose(D.sum(1), 0)  # constant perturbation is in the null space
    assert np.allclose(D[:16].max(1), 1.0)
    assert np.allclose(D[-12:].max(1), 0.5)


def test_rows_hold_relative_perturbation_of_the_model():
    m0 = np.full((2, 2, 2), 2.0)
    reg = model_regularization.Regularization(2, 2, 2, m0, weight=2.0)
    m = m0.copy()
    m[0, 0, 0] += 0.2  # +10% relative perturbation
    rows, cols, vals, rhs = reg.rows(m, first_row=10)
    assert reg.n_edges == 12 and reg.row_count() == 12
    assert rows.min() == 10 and rows.max() == 10 + 12 - 1
    s = 1 / np.sqrt(8)
    assert rhs[0] == pytest.approx(-2.0 * s * 0.1)
    assert np.allclose(reg.rows(m0, 0)[3], 0)  # starting model costs nothing


def test_nonuniform_depths_weight_smoothing_and_damping_by_depth_support():
    depths = np.array([0.0, 1.0, 3.0, 7.0])
    m0 = np.full((3, 1, 2), 2.0)
    reg = model_regularization.Regularization(2, 1, 3, m0, weight=1.0, damping=1.0, depths=depths)
    m = m0.copy()
    m[:, :, 1] *= 1.1
    rows, cols, values, rhs = reg.rows(m, 0)
    operator = np.zeros((reg.row_count(), m.size))
    operator[rows, cols] = values
    expected_h = np.sqrt(np.array([0.5, 1.5, 3.0]) / 5.0 * 3)
    expected_z = 0.5 * np.sqrt(1.5 / np.array([1.0, 2.0]))
    expected = np.r_[expected_h, np.repeat(expected_z, 2), np.repeat(expected_h, 2)] / (2 * np.sqrt(m.size))
    np.testing.assert_allclose(operator.max(axis=1), expected, rtol=1e-7)
    np.testing.assert_allclose(rhs, -operator @ (m - m0).ravel(), atol=1e-8)


def test_damping_rows_pull_towards_the_starting_model():
    m0 = np.full((2, 2, 2), 2.0)
    reg = model_regularization.Regularization(2, 2, 2, m0, weight=1.0, damping=0.5)
    m = m0 + 0.2
    rows, cols, vals, rhs = reg.rows(m, first_row=0)
    assert reg.row_count() == 12 + 8 and rows.max() == 19
    damp = rows >= 12
    s = 1 / np.sqrt(8)
    assert np.allclose(vals[damp], 0.5 * s * 0.5) and np.allclose(rhs[12:], -0.5 * s * 0.1, atol=1e-7)
    A = np.zeros((20, 8))
    np.add.at(A, (rows, cols), vals)
    dv = np.linalg.lstsq(A[12:], rhs[12:], rcond=None)[0]
    assert np.allclose(m.ravel() + dv, 2.0, atol=1e-6)
