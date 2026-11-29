"""Baseline invariants.

The exactness claim in `baselines` (fitting on weighted group means gives the
same coefficients as fitting on every row) is the one that could silently be
wrong, so it is tested against the direct fit rather than argued. The rest pin
behaviour the thesis asserts: B1 falls back to a constant on unseen targets,
and nothing is fitted on data the regime does not allow.
"""

from __future__ import annotations

import numpy as np
import pytest

from dti.baselines import (
    aggregate_by_group,
    fit_all,
    fit_single_tower,
    fit_target_mean,
    predict_target_mean,
)


def test_target_mean_is_the_per_target_mean():
    y = np.array([1.0, 3.0, 10.0, 20.0])
    targets = np.array([7, 7, 9, 9])
    means, global_mean = fit_target_mean(y, targets)
    assert means == {7: 2.0, 9: 15.0}
    assert global_mean == pytest.approx(8.5)


def test_unseen_target_falls_back_to_the_global_mean():
    """R3 and R4 hold out whole targets, so this is the normal case there, not
    an edge case."""
    y = np.array([1.0, 3.0])
    means, global_mean = fit_target_mean(y, np.array([7, 7]))
    preds, unseen_share = predict_target_mean(np.array([7, 42, 99]), means, global_mean)
    assert preds[0] == pytest.approx(2.0)
    assert preds[1] == preds[2] == pytest.approx(global_mean)
    assert unseen_share == pytest.approx(2 / 3)


def test_b1_is_constant_when_no_target_was_seen():
    """In R4 every test target is new, so B1 degenerates to one number. The
    metrics code returns nan for correlation against a constant prediction --
    that is the intended behaviour, not a failure."""
    y = np.array([1.0, 3.0, 5.0])
    means, global_mean = fit_target_mean(y, np.array([1, 1, 2]))
    preds, unseen_share = predict_target_mean(np.array([8, 9, 10]), means, global_mean)
    assert unseen_share == 1.0
    assert len(np.unique(preds)) == 1


def test_aggregate_by_group_returns_means_and_sizes():
    group = np.array([2, 1, 2, 1, 1])
    y = np.array([10.0, 1.0, 20.0, 3.0, 5.0])
    ids, means, counts = aggregate_by_group(group, y)
    assert ids.tolist() == [1, 2]
    assert means.tolist() == [3.0, 15.0]
    assert counts.tolist() == [3.0, 2.0]


def test_group_aggregation_is_exact_against_the_direct_fit():
    """The claim that makes B3 cheap: weighted group means give the same
    coefficients as every row. If this were only approximately true, B3's
    numbers would differ from an honest fit and nothing downstream would say so.
    """
    from sklearn.linear_model import Ridge

    rng = np.random.default_rng(0)
    n_groups, n_features = 12, 5
    features = rng.normal(size=(n_groups, n_features))
    # Unbalanced groups on purpose: with equal sizes the weighting is a no-op
    # and the test would pass even if the weights were ignored.
    group_train = np.repeat(np.arange(n_groups), rng.integers(1, 9, n_groups))
    y_train = features[group_train] @ rng.normal(size=n_features) + rng.normal(
        scale=0.3, size=len(group_train)
    )

    alpha = 1.0
    # Direct: every row, standardised on the same statistics the helper uses.
    ids, means, counts = aggregate_by_group(group_train, y_train)
    X_groups = features[ids]
    centre, scale = X_groups.mean(axis=0), X_groups.std(axis=0)
    scale[scale == 0] = 1.0

    direct = Ridge(alpha=alpha)
    direct.fit((features[group_train] - centre) / scale, y_train)

    grouped = Ridge(alpha=alpha)
    grouped.fit((X_groups - centre) / scale, means, sample_weight=counts)

    assert np.allclose(direct.coef_, grouped.coef_, atol=1e-8)
    assert direct.intercept_ == pytest.approx(grouped.intercept_, abs=1e-8)


def test_single_tower_only_sees_its_own_side():
    """B3 must predict the same value for every row of one target: it has no
    molecule information. If it varied, the feature matrix would be indexed
    wrongly and B3 would secretly be a two-tower model."""
    rng = np.random.default_rng(1)
    protein_features = rng.normal(size=(6, 4))
    target_train = np.array([0, 0, 1, 1, 2, 2])
    y_train = np.array([5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
    fit = fit_single_tower(protein_features, target_train, y_train)
    preds = fit.predict(np.array([0, 0, 0, 1, 1]))
    assert len(np.unique(np.round(preds, 10))) == 2
    assert preds[0] == pytest.approx(preds[1]) == pytest.approx(preds[2])


def test_single_tower_survives_a_constant_feature_column():
    """An ECFP bit that never fires in this regime's training set has zero
    variance; dividing by it would produce nan predictions."""
    features = np.zeros((4, 3))
    features[:, 0] = [1.0, 2.0, 3.0, 4.0]   # columns 1 and 2 are constant
    fit = fit_single_tower(features, np.array([0, 1, 2, 3]), np.array([1.0, 2.0, 3.0, 4.0]))
    preds = fit.predict(np.array([0, 1, 2, 3]))
    assert np.isfinite(preds).all()


def test_fit_all_returns_the_three_named_baselines():
    rng = np.random.default_rng(2)
    molecule_features = rng.normal(size=(10, 3))
    protein_features = rng.normal(size=(4, 5))
    compound_train = np.array([0, 1, 2, 3, 4, 5])
    target_train = np.array([0, 0, 1, 1, 2, 2])
    y_train = rng.normal(size=6) + 7
    fits = fit_all(
        y_train=y_train,
        target_train=target_train,
        compound_train=compound_train,
        molecule_features=molecule_features,
        protein_features=protein_features,
    )
    assert set(fits) == {"B1_target_mean", "B2_ligand_only", "B3_protein_only"}
    assert fits["B2_ligand_only"].meta["n_features"] == 3
    assert fits["B3_protein_only"].meta["n_features"] == 5
    # B3 aggregated 6 rows down to 3 targets; B2 saw 6 distinct compounds.
    assert fits["B3_protein_only"].meta["n_training_groups"] == 3
    assert fits["B2_ligand_only"].meta["n_training_groups"] == 6


def test_refitting_on_different_training_rows_changes_b1():
    """Guards the leakage rule: a target's mean is a property of the SPLIT, not
    of the target. If this did not change, B1 would be reusable across regimes
    and that reuse is exactly the leak the design forbids."""
    y = np.array([1.0, 2.0, 3.0, 4.0])
    targets = np.array([5, 5, 5, 5])
    first, _ = fit_target_mean(y[:2], targets[:2])
    second, _ = fit_target_mean(y[2:], targets[2:])
    assert first[5] != second[5]
