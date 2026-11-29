"""The three baselines. Nothing is interpretable without them.

An RMSE of 1.2 means nothing on its own. If predicting each target's training
mean already scores 1.3, the model has learned almost nothing; if the target
mean scores 1.9, it has learned a lot. These three floors say which world we
are in, and they are the cheapest part of the whole study.

What each one isolates:

* **B1 — target mean.** How much is explained by knowing *which* target, with
  no features at all. Pure memorisation. On an unseen target it has nothing to
  look up and falls back to the global training mean, which makes it a
  CONSTANT predictor in R3 and R4 -- correlation is then undefined, and
  `metrics` returns nan rather than a fake zero.
* **B2 — ligand only.** How much is explained by the molecule alone, ignoring
  the protein entirely. This is the ligand-bias floor: some compounds are
  simply potent or promiscuous across everything.
* **B3 — protein only.** The mirror image: how much is explained by the
  protein alone. Different from B1 because it predicts through the sequence
  embedding, so it generalises to targets never seen in training.

B2 and B3 are the single-tower ablations of M1. M1's advantage over the better
of the two is exactly the value of modelling the *interaction* rather than the
two sides separately -- which is the thing a DTI model claims to do, and the
thing that is easiest to not actually do (Bai et al.: a drug's or a target's
identity alone carries predictive power, so a model can score well without
learning any interaction).

Two implementation points that matter for correctness:

**Refitting.** Every baseline is fitted from scratch on each regime's training
rows. Computing B1 once over the whole dataset and reusing it in the
out-of-family regime would be leakage, and it is the single easiest mistake to
make here, since a target's mean looks like a property of the target rather
than of the training split.

**Exact aggregation.** B2 and B3 depend on one side only, so their feature
matrix has at most one distinct row per molecule (190,339) or per target
(565), while a training split has up to ~200,000 rows. For squared loss the
two are equivalent: the sum over rows splits into a weighted sum over group
means plus a within-group term that does not depend on the coefficients. So
fitting on group means with weights equal to group sizes gives IDENTICAL
coefficients -- including with ridge regularisation, since the penalty does not
involve the data. B3 therefore fits 565 rows instead of 200,000. This is an
exactness claim, so it is tested.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# Fixed in advance rather than tuned against each regime: a baseline exists to
# be a floor, and a floor that is quietly optimised per regime stops being
# comparable across regimes. The grid is wide enough that generalised
# cross-validation on the TRAINING rows can pick a sane value; validation and
# test data are never involved.
ALPHA_GRID = (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)


@dataclass
class BaselineFit:
    """A fitted baseline plus what it needed to fall back on."""

    name: str
    predict_fn: object = field(repr=False)
    meta: dict = field(default_factory=dict)

    def predict(self, *args, **kwargs) -> np.ndarray:
        return self.predict_fn(*args, **kwargs)  # type: ignore[operator]


def fit_target_mean(
    y_train: np.ndarray, target_train: np.ndarray
) -> tuple[dict, float]:
    """Per-target mean and the global mean to fall back on."""
    order = np.argsort(target_train, kind="stable")
    sorted_targets = target_train[order]
    sorted_y = y_train[order]
    uniques, starts = np.unique(sorted_targets, return_index=True)
    sums = np.add.reduceat(sorted_y, starts)
    counts = np.diff(np.append(starts, len(sorted_y)))
    means = sums / counts
    return dict(zip(uniques.tolist(), means.tolist())), float(y_train.mean())


def predict_target_mean(
    target_eval: np.ndarray, means: dict, global_mean: float
) -> tuple[np.ndarray, float]:
    """Predictions and the share that had to fall back to the global mean."""
    out = np.fromiter(
        (means.get(int(t), global_mean) for t in target_eval),
        dtype=np.float64,
        count=len(target_eval),
    )
    unseen = np.fromiter(
        (int(t) not in means for t in target_eval), dtype=bool, count=len(target_eval)
    )
    return out, float(unseen.mean())


def aggregate_by_group(
    group: np.ndarray, y: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Group ids, their mean y, and their sizes.

    The exactness argument in the module docstring: regressing on these means
    with these sizes as sample weights gives the same coefficients as
    regressing on every row.
    """
    order = np.argsort(group, kind="stable")
    sorted_group = group[order]
    sorted_y = y[order]
    uniques, starts = np.unique(sorted_group, return_index=True)
    counts = np.diff(np.append(starts, len(sorted_y)))
    sums = np.add.reduceat(sorted_y, starts)
    return uniques, sums / counts, counts.astype(np.float64)


def fit_single_tower(
    features: np.ndarray,
    group_train: np.ndarray,
    y_train: np.ndarray,
    *,
    alphas: tuple[float, ...] = ALPHA_GRID,
) -> BaselineFit:
    """Ridge on one side's features only, fitted on exact group aggregates.

    `features` is indexed by group id (compound index for B2, target index for
    B3). Standardisation is fitted on the training groups alone -- fitting a
    scaler on everything would leak the evaluation set's feature distribution,
    which is a real leak even though it carries no labels.
    """
    from sklearn.linear_model import RidgeCV

    groups, group_y, weights = aggregate_by_group(group_train, y_train)
    X = features[groups].astype(np.float64)

    mean = X.mean(axis=0)
    # Guard constant columns: a zero scale would divide by zero, and an ECFP
    # bit that never fires in this regime's training set is exactly that.
    scale = X.std(axis=0)
    scale[scale == 0] = 1.0
    X_scaled = (X - mean) / scale

    model = RidgeCV(alphas=alphas)
    model.fit(X_scaled, group_y, sample_weight=weights)

    def predict(group_eval: np.ndarray) -> np.ndarray:
        Xe = features[group_eval].astype(np.float64)
        return model.predict((Xe - mean) / scale)

    return BaselineFit(
        name="single_tower",
        predict_fn=predict,
        meta={
            "n_training_groups": int(len(groups)),
            "n_training_rows": int(len(y_train)),
            "alpha": float(model.alpha_),
            "n_features": int(X.shape[1]),
        },
    )


def fit_all(
    *,
    y_train: np.ndarray,
    target_train: np.ndarray,
    compound_train: np.ndarray,
    molecule_features: np.ndarray,
    protein_features: np.ndarray,
) -> dict[str, BaselineFit]:
    """Fit B1, B2 and B3 on one regime's training rows."""
    means, global_mean = fit_target_mean(y_train, target_train)

    def b1_predict(target_eval: np.ndarray, **_) -> np.ndarray:
        return predict_target_mean(target_eval, means, global_mean)[0]

    b1 = BaselineFit(
        name="B1_target_mean",
        predict_fn=b1_predict,
        meta={
            "n_targets_seen": len(means),
            "global_mean": global_mean,
            # Exposed rather than hidden in the closure: callers need them to
            # report the fallback share, which is how a regime's difficulty
            # shows up (100% means no test target was ever seen in training).
            "target_means": means,
        },
    )
    b2 = fit_single_tower(molecule_features, compound_train, y_train)
    b2.name = "B2_ligand_only"
    b3 = fit_single_tower(protein_features, target_train, y_train)
    b3.name = "B3_protein_only"
    return {b1.name: b1, b2.name: b2, b3.name: b3}
