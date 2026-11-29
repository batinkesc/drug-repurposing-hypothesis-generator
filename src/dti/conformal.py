"""The confidence layer: split-conformal prediction intervals and the
out-of-fold target reliability flag.

The design document calls this the product's main function rather than its
decoration, and three things about it are easy to get subtly wrong.

**What is produced is a prediction interval, not a confidence interval.** A
confidence interval covers a parameter; this covers the next observation. The
distinction is not pedantry here: a user reading "95% confidence" on a single
predicted affinity would take it as a statement about the model's certainty
rather than about where the measured value is likely to fall.

**The calibration split must be random, not grouped.** This is the exact
opposite of the inner early-stopping split, which has to be grouped the way
the regime is grouped (the error K61 caught in R4). Split-conformal's
guarantee rests on calibration and evaluation points being *exchangeable*
with each other, and grouping them apart is precisely what destroys that. The
two splits look alike and want opposite things, so the reason is written down
where both are used.

**The quantile is the k-th order statistic, not `numpy.quantile`.** The
finite-sample guarantee needs `k = ceil((n+1)(1-alpha))` of the sorted
absolute residuals. Interpolating between order statistics, which is what the
usual quantile function does, gives a slightly-too-small radius and quietly
voids the guarantee. When `k > n` -- too few calibration points to certify
the level at all -- the honest answer is an infinite radius, and this module
returns that rather than a finite number it cannot justify.

K35 fixes the scope: the simple version is implemented, one quantile per
novelty bucket. The dynamic applicability domain (dAD) work draws calibration
pairs from the compound-target neighbourhood; it is cited and not implemented,
and "local calibration not implemented" belongs in the limitations.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

# A bucket that cannot be calibrated carries this radius, and the report
# prints "kalibre edilemedi" instead of a number.
UNCERTIFIED = float("inf")


@dataclass(frozen=True)
class Calibration:
    """One conformal radius and what it was computed from."""

    radius: float
    n_calibration: int
    level: float

    @property
    def certified(self) -> bool:
        return math.isfinite(self.radius)

    @property
    def overshoot_bound(self) -> float:
        """How far above `level` the guaranteed coverage may sit.

        Split-conformal covers at least `level` and at most
        `level + 1/(n+1)`. Reporting this bound is what makes a measured
        coverage interpretable: a miss smaller than it is finite-sample noise,
        a miss larger than it is a real miss.
        """
        if self.n_calibration <= 0:
            return float("nan")
        return 1.0 / (self.n_calibration + 1)


@dataclass(frozen=True)
class Coverage:
    """Measured behaviour of an interval on held-out points."""

    n: int
    coverage: float
    mean_width: float
    median_width: float


def calibration_split(
    n_rows: int, fraction: float, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    """Split row positions into (calibration, evaluation).

    Random, deliberately: see the module docstring. `fraction` is the share
    that calibrates.
    """
    if not 0.0 < fraction < 1.0:
        raise ValueError(f"calibration_fraction must be in (0, 1), got {fraction}")
    rng = np.random.default_rng(seed)
    order = rng.permutation(n_rows)
    cut = int(round(n_rows * fraction))
    # Both sides must be non-empty for the split to mean anything.
    cut = min(max(cut, 1), n_rows - 1) if n_rows >= 2 else n_rows
    return np.sort(order[:cut]), np.sort(order[cut:])


def conformal_radius(residuals: np.ndarray, level: float) -> Calibration:
    """The split-conformal radius from absolute calibration residuals.

    `k = ceil((n+1) * level)` of the sorted residuals, as an order statistic.
    If `k > n` the level cannot be certified from this many points and the
    radius is infinite -- the interval would have to be the whole real line.
    """
    residuals = np.abs(np.asarray(residuals, dtype=np.float64))
    residuals = residuals[np.isfinite(residuals)]
    n = int(residuals.size)
    if n == 0:
        return Calibration(UNCERTIFIED, 0, level)
    k = math.ceil((n + 1) * level)
    if k > n:
        return Calibration(UNCERTIFIED, n, level)
    radius = float(np.sort(residuals)[k - 1])
    return Calibration(radius, n, level)


def measure_coverage(
    y_true: np.ndarray, y_pred: np.ndarray, radius: float
) -> Coverage:
    """Does the interval actually contain the measured value, and how wide is it.

    Width is `2 * radius` for every point here, because the simple version
    uses one radius per bucket. Mean and median are reported separately anyway
    so that a later locally-varying radius drops in without changing the
    report's shape.
    """
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    if y_true.size == 0:
        nan = float("nan")
        return Coverage(0, nan, nan, nan)
    if not math.isfinite(radius):
        # An uncertified bucket trivially covers everything; saying "1.0" here
        # would read as a success, so it is reported as not-a-number.
        nan = float("nan")
        return Coverage(int(y_true.size), nan, float("inf"), float("inf"))
    inside = np.abs(y_true - y_pred) <= radius
    widths = np.full(y_true.size, 2.0 * radius)
    return Coverage(
        n=int(y_true.size),
        coverage=float(inside.mean()),
        mean_width=float(widths.mean()),
        median_width=float(np.median(widths)),
    )


def calibrate_per_bucket(
    residuals: np.ndarray,
    buckets: np.ndarray,
    level: float,
    floor: int,
) -> dict[str, Calibration]:
    """One radius per novelty bucket, with the pre-registered sample floor.

    A bucket below `floor` is returned uncertified rather than given a radius
    from a handful of residuals: the design document's rule 2, fixed before
    any residual was seen.
    """
    out: dict[str, Calibration] = {}
    for bucket in np.unique(buckets):
        mask = buckets == bucket
        if int(mask.sum()) < floor:
            out[str(bucket)] = Calibration(UNCERTIFIED, int(mask.sum()), level)
            continue
        out[str(bucket)] = conformal_radius(residuals[mask], level)
    return out


def wilson_interval(
    successes: int, n: int, z: float = 1.959963984540054
) -> tuple[float, float]:
    """Wilson score interval for a proportion; 95% by default.

    Wilson rather than the normal approximation because the rates of interest
    here sit near 0 and 1 for the targets the flag is meant to catch, and the
    normal interval runs outside [0, 1] there -- which would be visible in the
    interface as a reliability bound of 1.04.
    """
    if n <= 0:
        return float("nan"), float("nan")
    p = successes / n
    denominator = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denominator
    half = (z / denominator) * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n))
    return max(0.0, centre - half), min(1.0, centre + half)


# The three states the flag can take. "Insufficient" is deliberately NOT the
# grey state: "the model is not better here" and "we do not know whether it is
# better here" send a user in different directions (design rule 3).
RELIABLE = "model ortalamadan iyi"
GREY = "gri: ortalamadan iyi değil"
INSUFFICIENT = "değerlendirme yetersiz"


@dataclass(frozen=True)
class TargetReliability:
    """Signal 2 for one target."""

    target: int
    n_out_of_fold: int
    beat_rate: float
    lower: float
    upper: float
    flag: str

    @property
    def decisive(self) -> bool:
        """Whether the Wilson interval excludes a coin flip.

        Reported as a count, not as a fourth flag: the design fixes three
        states and inventing a fourth after seeing the data would be the same
        move the project refuses elsewhere.
        """
        if not math.isfinite(self.lower) or not math.isfinite(self.upper):
            return False
        return self.lower > 0.5 or self.upper < 0.5


def target_reliability(
    y_true: np.ndarray,
    y_model: np.ndarray,
    y_baseline: np.ndarray,
    target_index: np.ndarray,
    floor: int,
) -> list[TargetReliability]:
    """Per-target rate at which the model's error beats the baseline's.

    Every array is out-of-fold: these are validation-fold predictions, so no
    target is judged on rows it was fitted on. Deciding this in-fold would be
    a leak that flatters the flag exactly where it is supposed to warn
    (design rule 4).
    """
    y_true = np.asarray(y_true, dtype=np.float64)
    model_error = np.abs(y_true - np.asarray(y_model, dtype=np.float64))
    baseline_error = np.abs(y_true - np.asarray(y_baseline, dtype=np.float64))
    beats = model_error < baseline_error

    out: list[TargetReliability] = []
    for target in np.unique(target_index):
        mask = target_index == target
        n = int(mask.sum())
        wins = int(beats[mask].sum())
        rate = wins / n if n else float("nan")
        if n < floor:
            out.append(
                TargetReliability(
                    int(target), n, rate, float("nan"), float("nan"), INSUFFICIENT
                )
            )
            continue
        lower, upper = wilson_interval(wins, n)
        out.append(
            TargetReliability(
                int(target), n, rate, lower, upper,
                RELIABLE if rate > 0.5 else GREY,
            )
        )
    return out
