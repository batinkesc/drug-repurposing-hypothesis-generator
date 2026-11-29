"""The confidence layer.

The claims worth pinning hardest: the radius is an order statistic rather
than an interpolated quantile (interpolating voids the finite-sample
guarantee), too few calibration points yield an infinite radius rather than a
number that cannot be justified, and "we do not know" is never collapsed into
"the model is not good here".
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from dti.conformal import (
    GREY,
    INSUFFICIENT,
    RELIABLE,
    calibrate_per_bucket,
    calibration_split,
    conformal_radius,
    measure_coverage,
    target_reliability,
    wilson_interval,
)


# --------------------------------------------------------------------------
# The radius
# --------------------------------------------------------------------------


def test_radius_is_an_order_statistic_not_an_interpolated_quantile():
    """`numpy.quantile` interpolates and returns a smaller radius, which
    silently voids the coverage guarantee."""
    residuals = np.arange(1.0, 101.0)          # 1..100
    calibration = conformal_radius(residuals, 0.80)
    # k = ceil(101 * 0.8) = 81, so the 81st smallest value, which is 81.0.
    assert calibration.radius == 81.0
    assert calibration.radius > float(np.quantile(residuals, 0.80))


def test_radius_uses_n_plus_one_so_it_is_conservative():
    """The +1 is the whole reason the guarantee is finite-sample."""
    residuals = np.arange(1.0, 11.0)           # n = 10
    # k = ceil(11 * 0.8) = 9  ->  the 9th smallest, 9.0; a naive 80th
    # percentile of 1..10 would be 8.2.
    assert conformal_radius(residuals, 0.80).radius == 9.0


def test_too_few_points_cannot_certify_the_level():
    """With n = 3 at 80%, k = ceil(4 * 0.8) = 4 > 3. The honest radius is
    infinite, not the largest residual."""
    calibration = conformal_radius(np.array([0.1, 0.2, 0.3]), 0.80)
    assert not calibration.certified
    assert math.isinf(calibration.radius)
    assert calibration.n_calibration == 3


def test_four_points_is_exactly_enough_at_eighty_percent():
    calibration = conformal_radius(np.array([1.0, 2.0, 3.0, 4.0]), 0.80)
    assert calibration.certified
    assert calibration.radius == 4.0           # k = ceil(5 * 0.8) = 4


def test_empty_calibration_is_uncertified_not_a_crash():
    calibration = conformal_radius(np.array([]), 0.80)
    assert not calibration.certified
    assert calibration.n_calibration == 0


def test_residuals_are_absolute_so_sign_cannot_shrink_the_radius():
    signed = np.array([-50.0, -40.0, 1.0, 2.0, 3.0])
    unsigned = np.array([50.0, 40.0, 1.0, 2.0, 3.0])
    assert conformal_radius(signed, 0.80).radius == (
        conformal_radius(unsigned, 0.80).radius
    )


def test_overshoot_bound_shrinks_with_calibration_size():
    """This bound is what makes a measured coverage interpretable."""
    small = conformal_radius(np.arange(1.0, 21.0), 0.80)
    large = conformal_radius(np.arange(1.0, 1001.0), 0.80)
    assert small.overshoot_bound == pytest.approx(1 / 21)
    assert large.overshoot_bound < small.overshoot_bound


# --------------------------------------------------------------------------
# Coverage
# --------------------------------------------------------------------------


def test_coverage_counts_points_inside_the_interval():
    y_true = np.array([0.0, 1.0, 5.0])
    y_pred = np.zeros(3)
    result = measure_coverage(y_true, y_pred, radius=1.0)
    assert result.coverage == pytest.approx(2 / 3)
    assert result.mean_width == 2.0


def test_the_boundary_counts_as_covered():
    result = measure_coverage(np.array([1.0]), np.array([0.0]), radius=1.0)
    assert result.coverage == 1.0


def test_an_uncertified_radius_does_not_report_perfect_coverage():
    """An infinite interval covers everything; printing 1.0 would read as a
    success rather than as a failure to calibrate."""
    result = measure_coverage(np.array([1.0, 2.0]), np.zeros(2), float("inf"))
    assert math.isnan(result.coverage)
    assert math.isinf(result.mean_width)


def test_a_conformal_radius_roughly_reaches_its_nominal_coverage():
    """End to end on exchangeable data: calibrate on one half, measure on the
    other, and land near 80%."""
    rng = np.random.default_rng(0)
    errors = rng.normal(size=4000)
    cal, evaluation = calibration_split(4000, 0.5, seed=1)
    radius = conformal_radius(errors[cal], 0.80).radius
    result = measure_coverage(errors[evaluation], np.zeros(evaluation.size), radius)
    assert 0.76 < result.coverage < 0.84


# --------------------------------------------------------------------------
# The calibration split
# --------------------------------------------------------------------------


def test_the_split_is_disjoint_and_covers_every_row():
    cal, evaluation = calibration_split(101, 0.5, seed=3)
    assert set(cal.tolist()) & set(evaluation.tolist()) == set()
    assert sorted(cal.tolist() + evaluation.tolist()) == list(range(101))


def test_the_split_is_reproducible_for_a_seed():
    assert calibration_split(50, 0.5, 7)[0].tolist() == (
        calibration_split(50, 0.5, 7)[0].tolist()
    )


def test_neither_side_of_the_split_is_empty():
    """A fraction that rounds to zero would leave nothing to calibrate on."""
    cal, evaluation = calibration_split(3, 0.01, seed=0)
    assert cal.size >= 1 and evaluation.size >= 1


def test_an_out_of_range_fraction_is_refused():
    with pytest.raises(ValueError, match="calibration_fraction"):
        calibration_split(10, 0.0, seed=0)


# --------------------------------------------------------------------------
# Per-bucket calibration
# --------------------------------------------------------------------------


def test_a_bucket_below_the_floor_gets_no_interval():
    """The pre-registered rule: report that it could not be calibrated rather
    than a radius from a handful of residuals."""
    residuals = np.arange(1.0, 121.0)
    buckets = np.array(["tanıdık"] * 110 + ["yeni"] * 10)
    out = calibrate_per_bucket(residuals, buckets, 0.80, floor=100)
    assert out["tanıdık"].certified
    assert not out["yeni"].certified
    assert out["yeni"].n_calibration == 10


def test_per_bucket_radii_differ_when_the_buckets_do():
    residuals = np.concatenate([np.full(200, 0.5), np.full(200, 4.0)])
    buckets = np.array(["tanıdık"] * 200 + ["ilişkili"] * 200)
    out = calibrate_per_bucket(residuals, buckets, 0.80, floor=100)
    assert out["tanıdık"].radius < out["ilişkili"].radius


def test_a_global_radius_misses_both_buckets_when_they_differ():
    """The actual experiment: one quantile over-covers the easy bucket and
    under-covers the hard one."""
    easy, hard = np.full(500, 0.5), np.full(500, 4.0)
    residuals = np.concatenate([easy, hard])
    global_radius = conformal_radius(residuals, 0.80).radius
    assert global_radius > easy.max()      # over-covers the easy bucket
    assert global_radius <= hard.max()     # and cannot exceed the hard one


# --------------------------------------------------------------------------
# Signal 2 -- target reliability
# --------------------------------------------------------------------------


def test_wilson_interval_stays_inside_zero_and_one():
    """The normal approximation does not, which would show up in the
    interface as a reliability bound above 1."""
    low, high = wilson_interval(30, 30)
    assert 0.0 <= low <= high <= 1.0
    # Exactly 1 in exact arithmetic; 1 - 1e-16 in float64, which is why this
    # is approx and not ==.
    assert high == pytest.approx(1.0)
    assert low > 0.8


def test_wilson_interval_narrows_with_more_samples():
    narrow = wilson_interval(300, 600)
    wide = wilson_interval(15, 30)
    assert (narrow[1] - narrow[0]) < (wide[1] - wide[0])


def test_wilson_on_no_samples_is_nan_not_a_crash():
    assert all(math.isnan(v) for v in wilson_interval(0, 0))


def test_a_target_below_the_floor_is_insufficient_not_grey():
    """"We do not know" must not be shown as "the model is not good here"."""
    y_true = np.array([5.0] * 5)
    rows = target_reliability(
        y_true, np.full(5, 5.0), np.full(5, 9.0), np.zeros(5, dtype=int), floor=30
    )
    assert rows[0].flag == INSUFFICIENT
    assert rows[0].flag != GREY
    assert rows[0].n_out_of_fold == 5


def test_a_target_the_model_wins_is_flagged_reliable():
    n = 40
    y_true = np.full(n, 5.0)
    rows = target_reliability(
        y_true, np.full(n, 5.1), np.full(n, 8.0), np.zeros(n, dtype=int), floor=30
    )
    assert rows[0].flag == RELIABLE
    assert rows[0].beat_rate == 1.0
    assert rows[0].decisive


def test_a_target_the_model_loses_is_flagged_grey():
    n = 40
    y_true = np.full(n, 5.0)
    rows = target_reliability(
        y_true, np.full(n, 9.0), np.full(n, 5.1), np.zeros(n, dtype=int), floor=30
    )
    assert rows[0].flag == GREY
    assert rows[0].beat_rate == 0.0


def test_a_coin_flip_target_is_not_called_decisive():
    """Half the rows won is a grey flag, but the interval must say it is not
    separable from chance."""
    n = 40
    y_true = np.full(n, 5.0)
    model = np.where(np.arange(n) < n // 2, 5.1, 9.0)
    baseline = np.where(np.arange(n) < n // 2, 8.0, 5.1)
    rows = target_reliability(
        y_true, model, baseline, np.zeros(n, dtype=int), floor=30
    )
    assert rows[0].beat_rate == pytest.approx(0.5)
    assert not rows[0].decisive


def test_targets_are_scored_separately():
    y_true = np.array([5.0] * 60)
    target = np.repeat([0, 1], 30)
    model = np.where(target == 0, 5.1, 9.0)
    baseline = np.where(target == 0, 8.0, 5.1)
    rows = {r.target: r for r in target_reliability(
        y_true, model, baseline, target, floor=30
    )}
    assert rows[0].flag == RELIABLE
    assert rows[1].flag == GREY


def test_a_tie_does_not_count_as_beating_the_baseline():
    """Equal error is not a win; counting it as one would inflate the flag on
    targets where the model has simply reproduced the mean."""
    n = 40
    y_true = np.full(n, 5.0)
    rows = target_reliability(
        y_true, np.full(n, 6.0), np.full(n, 6.0), np.zeros(n, dtype=int), floor=30
    )
    assert rows[0].beat_rate == 0.0
    assert rows[0].flag == GREY
