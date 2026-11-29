"""RT: the temporal split and K42's leakage control.

The claim this file exists for: a pair first reported before the cutoff must
not reach the test set, however late its latest measurement is. Without that,
an RT score can beat a random split -- the model is re-reading values it was
trained on -- and the split is worse than not having one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from dti.temporal import (
    UNKNOWN_YEAR,
    first_reporting_year,
    pairs_removed_by_leakage_control,
    temporal_split,
)


# --------------------------------------------------------------------------
# First reporting year
# --------------------------------------------------------------------------


def test_a_pair_is_dated_by_its_earliest_record():
    pair = pd.Series(["a", "a", "a", "b"])
    year = pd.Series([2019, 2023, 2010, 2024])
    earliest = first_reporting_year(pair, year)
    assert earliest["a"] == 2010
    assert earliest["b"] == 2024


def test_one_dated_record_is_enough_to_place_a_pair_in_time():
    """Treating the pair as undated would throw away the only fact that
    locates it."""
    pair = pd.Series(["a", "a", "a"])
    year = pd.Series([None, 1998, None])
    assert first_reporting_year(pair, year)["a"] == 1998


def test_a_pair_with_no_dated_record_is_unknown():
    pair = pd.Series(["a", "a"])
    year = pd.Series([None, None])
    assert first_reporting_year(pair, year)["a"] == UNKNOWN_YEAR


# --------------------------------------------------------------------------
# The leakage control
# --------------------------------------------------------------------------


def test_a_pair_remeasured_after_the_cutoff_stays_out_of_the_test_set():
    """K42. The pair has a 2023 measurement, but it was first reported in
    2019, so the model has seen its value: not a new interaction to find."""
    pair_of_row = np.array(["old", "new"])
    first = pd.Series({"old": 2019, "new": 2023})
    split = temporal_split(pair_of_row, first, cutoff_year=2021, val_fraction_of_train=0)
    assert split.fold.tolist() == ["train", "test"]


def test_the_number_of_pairs_the_control_removes_is_reported():
    """A reader cannot derive it from the fold counts, so it is computed."""
    pair = pd.Series(["old", "old", "new", "ancient"])
    year = pd.Series([2019, 2023, 2024, 1990])
    removed = pairs_removed_by_leakage_control(pair, year, cutoff_year=2021)
    assert removed == 1          # "old" only: "new" is genuinely new,
    #                              "ancient" has nothing after the cutoff


def test_a_pair_entirely_after_the_cutoff_is_not_counted_as_removed():
    pair = pd.Series(["new", "new"])
    year = pd.Series([2023, 2024])
    assert pairs_removed_by_leakage_control(pair, year, 2021) == 0


def test_unknown_year_pairs_go_to_training_never_to_test():
    """Fixed in advance: an undated record cannot be evidence about the
    future."""
    pair_of_row = np.array(["x", "y"])
    first = pd.Series({"x": UNKNOWN_YEAR, "y": 2024})
    split = temporal_split(pair_of_row, first, 2021, 0)
    assert split.fold.tolist() == ["train", "test"]
    assert split.n_pairs_unknown_year == 1


# --------------------------------------------------------------------------
# Fold construction
# --------------------------------------------------------------------------


def test_validation_is_the_most_recent_part_of_the_training_period():
    """A second temporal cut, so the order is train < val < test. A random
    validation fold would not have measured anything temporal."""
    pair_of_row = np.array([f"p{i}" for i in range(100)])
    first = pd.Series(
        {f"p{i}": 2000 + (i // 10) for i in range(100)}      # 2000..2009
    )
    split = temporal_split(pair_of_row, first, cutoff_year=2009, val_fraction_of_train=0.2)
    years = np.array([first[p] for p in pair_of_row])
    assert set(years[split.fold == "val"]) <= {2008, 2009}
    assert years[split.fold == "train"].max() < years[split.fold == "val"].min()


def test_no_pair_is_in_two_folds():
    pair_of_row = np.array(["a", "a", "b", "b", "c"])
    first = pd.Series({"a": 2010, "b": 2020, "c": 2024})
    split = temporal_split(pair_of_row, first, 2021, 0.2)
    by_pair = pd.DataFrame({"pair": pair_of_row, "fold": split.fold})
    assert (by_pair.groupby("pair")["fold"].nunique() == 1).all()


def test_the_counts_add_up_to_the_rows():
    pair_of_row = np.array([f"p{i % 20}" for i in range(200)])
    first = pd.Series({f"p{i}": 2005 + i for i in range(20)})
    split = temporal_split(pair_of_row, first, 2015, 0.2)
    assert sum(split.n_rows.values()) == 200
    assert split.n_pairs_total == 20


def test_a_cutoff_after_every_year_leaves_an_empty_test_set():
    """Then the honest output is an empty test set, not a reshuffled cutoff."""
    pair_of_row = np.array(["a", "b"])
    first = pd.Series({"a": 2001, "b": 2002})
    split = temporal_split(pair_of_row, first, 2030, 0)
    assert split.n_pairs_test == 0
    assert (split.fold == "test").sum() == 0


def test_zero_validation_fraction_produces_no_validation_fold():
    pair_of_row = np.array(["a", "b"])
    first = pd.Series({"a": 2001, "b": 2024})
    split = temporal_split(pair_of_row, first, 2021, 0.0)
    assert split.n_rows["val"] == 0
    assert split.val_years is None


def test_rows_of_the_same_pair_share_a_year_even_when_listed_apart():
    pair_of_row = np.array(["a", "b", "a"])
    first = pd.Series({"a": 2024, "b": 2001})
    split = temporal_split(pair_of_row, first, 2021, 0)
    assert split.fold.tolist() == ["test", "train", "test"]
    assert split.n_pairs_test == 1      # one pair, two rows
    assert split.n_rows["test"] == 2
