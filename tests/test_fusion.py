"""M1's fusion head, standardisation and inner split.

Three of these pin claims that would fail silently and in M1's favour: that
the standardiser never sees a held-out target, that no group straddles the
inner split, and that a prediction actually depends on both towers. A head
that ignored the protein half would train happily and score like B2.
"""

from __future__ import annotations

import numpy as np
import pytest
import torch

from dti.fusion import (
    grouping_for,
    row_groups,
    FusionHead,
    Standardiser,
    inner_split,
    predict,
    train_head,
)

CPU = torch.device("cpu")


# --------------------------------------------------------------------------
# Standardisation
# --------------------------------------------------------------------------


def test_statistics_come_only_from_the_given_rows():
    """The leakage claim. Row 2 is a held-out target with a wild vector; it
    must not move the mean that scales the model's inputs."""
    table = np.array([[1.0, 1.0], [3.0, 3.0], [1000.0, 1000.0]], dtype=np.float32)
    fitted = Standardiser.fit(table, np.array([0, 1]))
    assert fitted.mean == pytest.approx([2.0, 2.0])
    assert fitted.std == pytest.approx([1.0, 1.0])


def test_rows_are_weighted_by_how_often_they_appear():
    """A target with many measurements weighs more, because that is the
    distribution the model trains on."""
    table = np.array([[0.0], [10.0]], dtype=np.float32)
    balanced = Standardiser.fit(table, np.array([0, 1]))
    skewed = Standardiser.fit(table, np.array([0, 0, 0, 1]))
    assert balanced.mean == pytest.approx([5.0])
    assert skewed.mean == pytest.approx([2.5])


def test_applying_centres_and_scales_the_fitted_rows():
    rng = np.random.default_rng(0)
    table = rng.normal(loc=7.0, scale=3.0, size=(200, 5)).astype(np.float32)
    rows = np.arange(200)
    standardised = Standardiser.fit(table, rows).apply(table)
    assert standardised[rows].mean(axis=0) == pytest.approx(np.zeros(5), abs=1e-5)
    assert standardised[rows].std(axis=0) == pytest.approx(np.ones(5), abs=1e-4)


def test_a_constant_dimension_does_not_become_nan():
    """Dividing by a zero spread would produce NaN and poison every batch."""
    table = np.array([[1.0, 5.0], [2.0, 5.0]], dtype=np.float32)
    standardised = Standardiser.fit(table, np.array([0, 1])).apply(table)
    assert np.isfinite(standardised).all()
    assert standardised[:, 1] == pytest.approx([0.0, 0.0])


def test_fitting_on_nothing_is_refused():
    with pytest.raises(ValueError, match="zero rows"):
        Standardiser.fit(np.zeros((2, 2), dtype=np.float32), np.array([], dtype=int))


# --------------------------------------------------------------------------
# The inner early-stopping split
# --------------------------------------------------------------------------


def test_no_group_appears_on_both_sides():
    """The whole purpose. If a target straddled the split, early stopping
    would be choosing the epoch on data the fit had already seen."""
    rows = np.arange(100)
    groups = np.repeat(np.arange(20), 5)
    fit, stop = inner_split(rows, groups, 0.2, seed=0)
    assert set(groups[fit]).isdisjoint(set(groups[stop]))


def test_the_split_covers_every_row_exactly_once():
    rows = np.arange(100)
    groups = np.repeat(np.arange(20), 5)
    fit, stop = inner_split(rows, groups, 0.2, seed=0)
    assert sorted(np.concatenate([fit, stop]).tolist()) == rows.tolist()


def test_the_held_out_share_is_about_what_was_asked():
    """Only about: whole groups are indivisible and their sizes are uneven."""
    rows = np.arange(1000)
    groups = np.repeat(np.arange(100), 10)
    _, stop = inner_split(rows, groups, 0.1, seed=1)
    assert 0.05 <= len(stop) / len(rows) <= 0.2


def test_the_split_is_reproducible_for_a_seed():
    rows = np.arange(100)
    groups = np.repeat(np.arange(20), 5)
    first = inner_split(rows, groups, 0.2, seed=3)
    second = inner_split(rows, groups, 0.2, seed=3)
    assert first[0].tolist() == second[0].tolist()
    assert first[1].tolist() == second[1].tolist()


def test_ungrouped_split_is_random_rows():
    """R1 only, where the outer split is random too."""
    rows = np.arange(100)
    fit, stop = inner_split(rows, None, 0.2, seed=0)
    assert len(stop) == 20
    assert sorted(np.concatenate([fit, stop]).tolist()) == rows.tolist()


def test_a_single_group_cannot_be_split():
    with pytest.raises(ValueError, match="at least two groups"):
        inner_split(np.arange(10), np.zeros(10, dtype=int), 0.2, seed=0)


def test_rows_are_a_subset_not_the_whole_dataset():
    """`rows` are the regime's training rows, so `groups` is indexed by them
    and the returned rows must still be dataset row numbers."""
    rows = np.array([5, 6, 7, 8])
    groups = np.arange(10) // 2          # one group per two dataset rows
    fit, stop = inner_split(rows, groups, 0.5, seed=0)
    assert set(np.concatenate([fit, stop]).tolist()) == {5, 6, 7, 8}
    assert set(groups[fit]).isdisjoint(set(groups[stop]))


# --------------------------------------------------------------------------
# The head
# --------------------------------------------------------------------------


def test_the_head_returns_one_number_per_row():
    head = FusionHead(4, 6, [8], 0.0)
    out = head(torch.zeros(3, 4), torch.zeros(3, 6))
    assert out.shape == (3,)


def test_a_prediction_depends_on_both_towers():
    """A head wired to ignore the protein half would train happily and score
    like the ligand-only baseline."""
    torch.manual_seed(0)
    head = FusionHead(4, 6, [8], 0.0).eval()
    molecule, protein = torch.ones(1, 4), torch.ones(1, 6)
    base = head(molecule, protein)
    assert not torch.allclose(base, head(molecule * -1, protein))
    assert not torch.allclose(base, head(molecule, protein * -1))


# --------------------------------------------------------------------------
# Training and prediction
# --------------------------------------------------------------------------


def tiny_problem(n_rows: int = 400):
    """A learnable toy: y depends on one molecule and one protein dimension."""
    rng = np.random.default_rng(0)
    molecule = rng.normal(size=(40, 4)).astype(np.float32)
    protein = rng.normal(size=(5, 6)).astype(np.float32)
    compound_index = rng.integers(0, 40, n_rows)
    target_index = rng.integers(0, 5, n_rows)
    y = molecule[compound_index, 0] + 2.0 * protein[target_index, 1]
    return (
        torch.from_numpy(molecule),
        torch.from_numpy(protein),
        torch.from_numpy(compound_index),
        torch.from_numpy(target_index),
        torch.from_numpy(y.astype(np.float32)),
    )


def fit_tiny(epochs: int = 20, patience: int = 5):
    molecule, protein, compound_index, target_index, y = tiny_problem()
    rows = np.arange(len(y))
    fit_rows, stop_rows = inner_split(rows, None, 0.2, seed=0)
    result = train_head(
        molecule=molecule,
        protein=protein,
        compound_index=compound_index,
        target_index=target_index,
        y=y,
        fit_rows=fit_rows,
        stop_rows=stop_rows,
        hidden_sizes=[16],
        dropout=0.0,
        lr=1e-2,
        weight_decay=0.0,
        epochs=epochs,
        patience=patience,
        batch_size=64,
        seed=0,
        device=CPU,
    )
    return result, (molecule, protein, compound_index, target_index, y), stop_rows


def test_training_learns_something_on_a_learnable_problem():
    result, (molecule, protein, compound_index, target_index, y), stop = fit_tiny()
    predicted = predict(
        result.model, molecule, protein, compound_index, target_index, stop, 128
    )
    truth = y.numpy()[stop]
    constant = float(np.sqrt(np.mean((truth - truth.mean()) ** 2)))
    fitted = float(np.sqrt(np.mean((truth - predicted) ** 2)))
    assert fitted < constant


def test_the_returned_model_is_the_best_epoch_not_the_last():
    """With patience 10 the last epoch's weights would be ten epochs past the
    best. The restored model must reproduce the reported inner RMSE."""
    result, (molecule, protein, compound_index, target_index, y), stop = fit_tiny()
    predicted = predict(
        result.model, molecule, protein, compound_index, target_index, stop, 128
    )
    recomputed = float(np.sqrt(np.mean((y.numpy()[stop] - predicted) ** 2)))
    assert recomputed == pytest.approx(result.best_inner_rmse, rel=1e-5)
    assert 1 <= result.best_epoch <= result.epochs_run


def test_predictions_follow_the_row_order_they_were_asked_for():
    """The indexing claim: a reordered request must return reordered values,
    not the same values in the original order."""
    result, (molecule, protein, compound_index, target_index, _), _ = fit_tiny(epochs=2)
    wanted = np.array([7, 2, 2, 0])
    out = predict(
        result.model, molecule, protein, compound_index, target_index, wanted, 2
    )
    each = {
        row: predict(
            result.model,
            molecule,
            protein,
            compound_index,
            target_index,
            np.array([row]),
            1,
        )[0]
        for row in (0, 2, 7)
    }
    assert out == pytest.approx([each[7], each[2], each[2], each[0]])


def test_patience_stops_before_the_epoch_budget():
    """A problem with nothing left to learn must not run all 100 epochs."""
    molecule, protein, compound_index, target_index, _ = tiny_problem()
    noise = torch.from_numpy(
        np.random.default_rng(1).normal(size=len(compound_index)).astype(np.float32)
    )
    rows = np.arange(len(noise))
    fit_rows, stop_rows = inner_split(rows, None, 0.2, seed=0)
    result = train_head(
        molecule=molecule,
        protein=protein,
        compound_index=compound_index,
        target_index=target_index,
        y=noise,
        fit_rows=fit_rows,
        stop_rows=stop_rows,
        hidden_sizes=[32],
        dropout=0.0,
        lr=1e-2,
        weight_decay=0.0,
        epochs=100,
        patience=3,
        batch_size=64,
        seed=0,
        device=CPU,
    )
    assert result.epochs_run < 100


def test_weighted_statistics_match_the_gathered_computation():
    """`fit` never materialises `table[rows]`; it must still be that number.

    Uneven repeats on purpose: with equal weights the weighted form reduces to
    the plain one and this test would pass even if the weights were ignored.
    """
    rng = np.random.default_rng(2)
    table = rng.normal(size=(50, 7)).astype(np.float32)
    rows = rng.integers(0, 50, 900)
    fitted = Standardiser.fit(table, rows)
    gathered = table[rows].astype(np.float64)
    assert fitted.mean == pytest.approx(gathered.mean(axis=0), rel=1e-6)
    assert fitted.std == pytest.approx(gathered.std(axis=0), rel=1e-6)


def test_a_table_row_no_training_row_uses_is_ignored():
    """The leakage claim again, at the size it actually runs: an unused table
    row must not reach the statistics even though the block containing it is
    read."""
    table = np.array([[1.0], [3.0], [1e6]], dtype=np.float32)
    fitted = Standardiser.fit(table, np.array([0, 1, 1]))
    assert fitted.mean == pytest.approx([7.0 / 3.0])
    assert np.isfinite(fitted.std).all()


def test_trailing_mode_holds_out_the_highest_key_values():
    """RT's rule. A random inner split would stop the model on the same period
    it trains on -- the K61 error, repeated."""
    rows = np.arange(100)
    year = np.repeat(np.arange(2010, 2020), 10)
    fit, stop = inner_split(rows, year, 0.2, seed=0, mode="trailing")
    assert set(year[stop]) == {2018, 2019}
    assert year[fit].max() < year[stop].min()


def test_trailing_mode_is_not_affected_by_the_seed():
    """There is nothing random about taking the latest years."""
    rows = np.arange(50)
    year = np.repeat(np.arange(2015, 2020), 10)
    first = inner_split(rows, year, 0.2, seed=1, mode="trailing")
    second = inner_split(rows, year, 0.2, seed=99, mode="trailing")
    assert first[1].tolist() == second[1].tolist()


def test_trailing_mode_needs_a_key():
    with pytest.raises(ValueError, match="ordered key"):
        inner_split(np.arange(10), None, 0.2, seed=0, mode="trailing")


def test_an_unknown_inner_split_mode_is_refused():
    """Rather than silently falling back to a random split, which is the one
    failure mode that would quietly undo the regime's design."""
    with pytest.raises(ValueError, match="unknown inner split mode"):
        inner_split(np.arange(10), np.zeros(10, dtype=int), 0.2, 0, mode="temporal")


def test_every_configured_grouping_has_a_mode():
    """The bug this test exists for: `09_m1.py` gained the "temporal" grouping
    for RT and `10_diagnostics.py` kept its own copy of the map without it, so
    diagnosing RT died on a KeyError after ten minutes of fitting. One table
    now, and this checks the config cannot name a grouping it lacks."""
    from dti.config import load_config
    from dti.fusion import INNER_MODES

    configured = load_config()["models"]["m1_frozen_lm"]["head"]["inner_grouping"]
    unknown = set(configured.values()) - set(INNER_MODES)
    assert not unknown, f"no inner_split mode for {unknown}"


def test_the_longest_matching_prefix_wins():
    mapping = {"R1": "random", "R4": "random", "R4b": "target"}
    assert grouping_for("R4b_gpcr", mapping) == "target"
    assert grouping_for("R4a_gpcr", mapping) == "random"


def test_an_unconfigured_regime_raises():
    """Rather than falling through to a random split, which would quietly undo
    the regime's design."""
    with pytest.raises(KeyError, match="no inner grouping configured"):
        grouping_for("RX", {"R1": "random"})


def test_row_groups_tolerates_a_missing_temporal_key(tmp_path):
    """RT's year file does not exist until 11_rt_split.py has run; the other
    groupings must still load. Synthetic cluster files, so this runs on a
    machine where the pipeline has not (the family key: tests/test_inner.py)."""
    np.save(tmp_path / "compound_clusters.npy", np.array([3, 4]))
    np.save(tmp_path / "target_clusters.npy", np.array([5, 6]))
    groups = row_groups(tmp_path, np.array([0, 1]), np.array([0, 1]))
    assert set(groups) == {"random", "compound", "target", "temporal", "family"}
    assert groups["random"] is None
    assert groups["temporal"] is None
    assert len(groups["compound"]) == 2
