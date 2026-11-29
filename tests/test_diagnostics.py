"""Stage 8 diagnostics.

The claim that matters most: a substitution never returns the original entity.
If it sometimes did, a model that ignores the protein entirely and a model that
reads it perfectly would both show a small error increase, and the test would
be unable to tell them apart -- while still producing a plausible number.
"""

from __future__ import annotations

import numpy as np
import pytest

from dti.diagnostics import (
    between_group_share,
    substitute,
    substituted_indices,
)


# --------------------------------------------------------------------------
# Substitution
# --------------------------------------------------------------------------


def test_no_row_keeps_its_own_entity():
    """The whole point. Rejection sampling gets this right in expectation;
    the offset construction gets it right every time."""
    rng = np.random.default_rng(0)
    entities = rng.integers(0, 10, 5_000)
    swapped = substitute(entities, None, rng)
    assert not (swapped == entities).any()


def test_a_within_group_swap_stays_in_the_group():
    rng = np.random.default_rng(0)
    entity_group = np.repeat([0, 1, 2], 4)        # 12 entities, 3 groups of 4
    entities = rng.integers(0, 12, 2_000)
    swapped = substitute(entities, entity_group, rng)
    assert (entity_group[swapped] == entity_group[entities]).all()
    assert not (swapped == entities).any()


def test_a_global_swap_crosses_groups():
    """Otherwise the global swap would be a second within-group swap and the
    reference scale for D3 would be no reference at all."""
    rng = np.random.default_rng(1)
    entity_group = np.repeat([0, 1], 10)
    entities = rng.integers(0, 20, 2_000)
    swapped = substitute(entities, None, rng)
    assert (entity_group[swapped] != entity_group[entities]).any()


def test_every_other_member_is_reachable():
    """Uniform over the n-1 others, not just the neighbour: a swap that always
    picked the next entity would correlate the replacement with the original."""
    rng = np.random.default_rng(2)
    entities = np.zeros(4_000, dtype=np.int64)
    entity_group = np.zeros(5, dtype=np.int64)
    swapped = substitute(entities, entity_group, rng)
    assert set(swapped.tolist()) == {1, 2, 3, 4}
    counts = np.bincount(swapped, minlength=5)[1:]
    assert counts.min() > 0.5 * counts.max()      # roughly even


def test_a_group_with_one_member_is_an_error():
    """A silent no-op would read as a model that survived the swap."""
    entity_group = np.array([0, 1, 1])
    with pytest.raises(ValueError, match="nothing to swap with"):
        substitute(np.array([0, 1, 2]), entity_group, np.random.default_rng(0))


def test_substitution_is_reproducible_for_a_seed():
    entities = np.arange(50) % 7
    first = substitute(entities, None, np.random.default_rng(5))
    second = substitute(entities, None, np.random.default_rng(5))
    assert first.tolist() == second.tolist()


# --------------------------------------------------------------------------
# D5: the target prior
# --------------------------------------------------------------------------


def test_a_value_determined_by_its_group_is_entirely_between_group():
    """What a model collapsed onto the target prior looks like."""
    groups = np.repeat([0, 1, 2], 4)
    values = np.repeat([1.0, 5.0, 9.0], 4)
    split = between_group_share(values, groups)
    assert split.between_share == pytest.approx(1.0)
    assert split.within_sd == pytest.approx(0.0)


def test_a_value_independent_of_its_group_is_barely_between_group():
    rng = np.random.default_rng(0)
    groups = np.repeat(np.arange(50), 40)
    values = rng.normal(size=groups.size)
    split = between_group_share(values, groups)
    assert abs(split.between_share) < 0.1


def test_the_split_separates_within_from_total():
    groups = np.array([0, 0, 1, 1])
    values = np.array([0.0, 2.0, 10.0, 12.0])
    split = between_group_share(values, groups)
    # Within each group the spread is +-1; between them it is much larger.
    assert split.within_sd == pytest.approx(1.0)
    assert split.total_sd > 5.0
    assert 0.9 < split.between_share < 1.0


def test_singleton_groups_read_as_fully_between_group():
    """Documented trap: with one row per group there is no within-group
    variance to find, so any values at all look group-determined."""
    groups = np.arange(10)
    values = np.random.default_rng(0).normal(size=10)
    assert between_group_share(values, groups).between_share == pytest.approx(1.0)


def test_constant_values_do_not_divide_by_zero():
    split = between_group_share(np.ones(10), np.repeat([0, 1], 5))
    assert np.isnan(split.between_share)
    assert split.total_sd == pytest.approx(0.0)


def test_empty_input_returns_nan_rather_than_raising():
    split = between_group_share(np.array([]), np.array([]))
    assert np.isnan(split.between_share)


# --------------------------------------------------------------------------
# Substitution pools: the swap must stay inside the evaluation fold
# --------------------------------------------------------------------------


def eval_fold():
    """Six targets in two families; the fold uses only targets 0, 1 and 4."""
    family = np.array([0, 0, 0, 1, 1, 1])
    present_targets = np.array([True, True, False, False, True, False])
    target_index = np.array([0, 1, 1, 4, 4, 0])
    compound_index = np.array([0, 1, 2, 3, 0, 1])
    present_molecules = np.array([True, True, True, True, False])
    return family, present_targets, target_index, compound_index, present_molecules


def test_a_swap_never_draws_a_target_the_fold_does_not_contain():
    """In R3 the other 478 targets were memorised in training; swapping one in
    would raise the error for the wrong reason."""
    family, present_t, target_index, compound_index, present_m = eval_fold()
    for kind in ("protein_within_family", "protein_global"):
        usable, _, protein_rows = substituted_indices(
            compound_index, target_index, family, present_m, present_t, kind, seed=0
        )
        assert present_t[protein_rows[usable]].all()


def test_the_within_family_swap_stays_in_the_family():
    family, present_t, target_index, compound_index, present_m = eval_fold()
    usable, _, protein_rows = substituted_indices(
        compound_index, target_index, family, present_m, present_t,
        "protein_within_family", seed=0,
    )
    assert (family[protein_rows[usable]] == family[target_index[usable]]).all()
    assert not (protein_rows[usable] == target_index[usable]).any()


def test_a_lone_target_in_its_family_is_dropped_not_left_unswapped():
    """Target 4 is the only present member of family 1. Leaving its rows
    unswapped would dilute the measured effect toward zero -- the direction
    that exonerates the model."""
    family, present_t, target_index, compound_index, present_m = eval_fold()
    usable, _, _ = substituted_indices(
        compound_index, target_index, family, present_m, present_t,
        "protein_within_family", seed=0,
    )
    assert usable.tolist() == [True, True, True, False, False, True]


def test_the_global_swap_can_cross_families_but_not_the_fold():
    family, present_t, target_index, compound_index, present_m = eval_fold()
    usable, _, protein_rows = substituted_indices(
        compound_index, target_index, family, present_m, present_t,
        "protein_global", seed=0,
    )
    assert usable.all()        # three present targets, so every row can swap
    assert present_t[protein_rows].all()
    assert (family[protein_rows] != family[target_index]).any()


def test_the_molecule_swap_touches_only_the_molecule_side():
    family, present_t, target_index, compound_index, present_m = eval_fold()
    usable, molecule_rows, protein_rows = substituted_indices(
        compound_index, target_index, family, present_m, present_t,
        "molecule_global", seed=0,
    )
    assert protein_rows.tolist() == target_index.tolist()
    assert not (molecule_rows[usable] == compound_index[usable]).any()
    assert present_m[molecule_rows[usable]].all()


def test_each_substitution_uses_its_own_permutation():
    """Sharing one would correlate the within-family and global replacements
    and make their difference harder to read."""
    family, present_t, target_index, compound_index, present_m = eval_fold()
    _, _, within = substituted_indices(
        compound_index, target_index, family, present_m, present_t,
        "protein_within_family", seed=7,
    )
    _, _, glob = substituted_indices(
        compound_index, target_index, family, present_m, present_t,
        "protein_global", seed=7,
    )
    assert within.tolist() != glob.tolist()
