"""One DSurfTomo iteration's system: dnrm2, DWS, residual statistics, Huber weights."""

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import dsurf_system as S  # noqa: E402


def test_dnrm2_is_the_scaled_sum_of_squares():
    assert S.dnrm2(np.array([3.0, 0.0, -4.0], np.float32)) == np.float32(5.0)
    assert S.dnrm2(np.array([-2.5], np.float32)) == np.float32(2.5)
    assert S.dnrm2(np.zeros(0, np.float32)) == 0


def test_dws_and_statistics_in_single_precision():
    largest, average = S.dws([0, 1, 1], np.array([-1.0, 2.0, 0.5], np.float32), 4)
    assert (largest, average) == (2.5, np.float32(3.5) / 4)
    mean, std, rms = S.residual_statistics(np.array([0.1, -0.1, 0.3], np.float32))
    assert mean == np.float32(np.float32(0.3) / 3) or abs(mean - 0.1) < 1e-7
    assert abs(std - np.std([0.1, -0.1, 0.3])) < 1e-6 and abs(rms - np.sqrt(0.11 / 3)) < 1e-6


def test_huber_weights_are_centred_symmetric_and_bound_the_pull_of_outliers():
    r = np.r_[np.linspace(-1, 1, 41), 10.0, -10.0].astype(np.float32)
    weights, weighted = S.huber_weights(r, 3.0)
    assert np.all(weights[:-2] == 1) and 0 < weights[-2] == weights[-1] < 1
    assert np.allclose(weighted, weights * r)
    _, scale = S.robust_centre_scale(r)
    assert np.allclose(weights[-2:] ** 2 * 10.0, 3.0 * scale[-2:])  # the pull w^2 |r| is that of the threshold


def test_weights_per_period_do_not_downweight_the_noisier_period():
    rng = np.random.default_rng(1)
    short, long_ = rng.normal(0, 0.01, 200), rng.normal(0, 0.04, 200)  # spread proportional to the period
    r = np.r_[short, long_].astype(np.float32)
    periods = np.r_[np.full(200, 1), np.full(200, 2)]
    pooled, _ = S.huber_weights(r, 3.0)
    split, _ = S.huber_weights(r, 3.0, periods)
    assert (pooled[200:] < 1).sum() > 20  # one MAD for both downweights the long period's ordinary values
    assert (split < 1).sum() <= 6  # about 0.27 % of normal values lie beyond 3 sigma


def test_small_periods_borrow_their_nearest_neighbours():
    r = np.r_[np.zeros(30), [0.0, 1.0]].astype(np.float32) + np.r_[np.linspace(-0.1, 0.1, 30), [0, 0]].astype(
        np.float32
    )
    periods = np.r_[np.full(30, 1), [2, 2]]
    centre, scale = S.robust_centre_scale(r, periods, min_rows=20)
    assert scale[-1] == scale[0] > 0  # period 2 (2 rows) is pooled with period 1
    weights, _ = S.huber_weights(r, 3.0, periods, min_rows=20)
    assert weights[-1] < 1 and weights[-2] == 1


def test_a_sparse_period_is_pooled_only_with_its_own_kind():
    """inv.data both: the group periods are numbered after the phase periods; the last phase period, short of rows,
    must not borrow the first group period's residuals (other errors), only the phase periods before it."""
    rng = np.random.default_rng(4)
    phase, group = rng.normal(0, 0.01, 40), rng.normal(0, 0.2, 40)  # group travel times: much larger errors
    r = np.r_[phase, [0.05], group].astype(np.float32)  # period 2 (phase): one row, 5 sigma of the phase times
    periods = np.r_[np.full(40, 1), [2], np.full(40, 3)]
    mixed, _ = S.huber_weights(r, 3.0, periods, min_rows=20)
    split, _ = S.huber_weights(r, 3.0, periods, min_rows=20, kinds=periods == 3)
    assert mixed[40] == 1 and split[40] < 1  # judged against the group times it passes; against the phase times not
