"""Smoothing and damping of the 3-D relative velocity perturbation."""

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import model_regularization  # noqa: E402


def test_smoothing_without_depths_covers_adjacent_pairs():
    rows, cols, vals, n_edges = model_regularization.smoothing_operator(3, 4, 2, z_ratio=0.5)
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
    assert reg.n_smooth == 12 and reg.row_count() == 12
    assert rows.min() == 10 and rows.max() == 10 + 12 - 1
    s = 1 / np.sqrt(8)
    assert rhs[0] == pytest.approx(-2.0 * s * 0.1)
    assert np.allclose(reg.rows(m0, 0)[3], 0)  # starting model costs nothing


def test_nonuniform_depths_cap_support_and_penalize_vertical_slope_changes():
    depths = np.array([0.0, 1.0, 3.0, 7.0])
    m0 = np.full((3, 1, 2), 2.0)
    reg = model_regularization.Regularization(2, 1, 3, m0, weight=1.0, damping=1.0, depths=depths)
    m = m0.copy()
    m[:, :, 1] *= 1.1
    rows, cols, values, rhs = reg.rows(m, 0)
    operator = np.zeros((reg.row_count(), m.size))
    operator[rows, cols] = values
    h = np.array([np.sqrt(1 / 3), 1.0, 1.0])
    expected = np.zeros_like(operator)
    expected[:3, :] = np.kron(np.diag(h), [[1, -1]])
    expected[3:5, :] = np.kron(0.5 * np.sqrt(1.5) * np.array([[4 / 3, -2, 2 / 3]]), np.eye(2))
    expected[5:9, :] = np.kron(
        0.5 * np.sqrt(3.0 / np.array([[1.0], [2.0]])) * np.array([[1, -1, 0], [0, 1, -1]]),
        np.eye(2),
    )
    expected[9:, :] = np.diag(np.repeat(h, 2))
    np.testing.assert_allclose(operator, expected / (2 * np.sqrt(m.size)), rtol=1e-7)
    # The interior vertical rows leave a linear profile alone even across unequal intervals.
    np.testing.assert_allclose(operator[3:5] @ np.repeat(depths[:-1], 2), 0, atol=1e-8)
    np.testing.assert_allclose(rhs, -operator @ (m - m0).ravel(), atol=1e-8)
    np.testing.assert_array_equal(model_regularization.depth_weights([0, 1, 3, 70]), h)


def test_single_inverted_depth_has_only_horizontal_smoothing():
    rows, cols, values, count = model_regularization.smoothing_operator(2, 1, 1, depths=[0, 7])
    assert count == 1
    np.testing.assert_array_equal(rows, [0, 0])
    np.testing.assert_array_equal(cols, [0, 1])
    np.testing.assert_array_equal(values, [1, -1])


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


def test_a_smooth_model_costs_the_same_horizontal_smoothing_on_any_grid():
    wavelength = 0.6  # km: the differences are taken over a third of it, whatever the spacing h
    cost = []
    for h, nx in ((0.1, 21), (0.2, 11)):
        u = 0.1 * np.arange(nx) * h  # +10 % per km along x
        rows, cols, vals, n = model_regularization.smoothing_operator(nx, 1, 1, h_scale=wavelength / 3 / h)
        du = np.zeros(n)
        np.add.at(du, rows, vals * u[cols])
        cost.append(np.mean(du**2))
    assert np.isclose(cost[0], cost[1]) and np.isclose(cost[0], (0.1 * wavelength / 3) ** 2)
