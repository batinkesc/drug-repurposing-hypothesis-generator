"""RT: the temporal split, and the leakage control that makes it mean anything.

A temporal split is the closest thing in this project to how the tool would
actually be used -- train on the past, answer about the future -- which is why
the design document makes it the source of the product's stated hit rate.

**It cannot be built on the deduplicated dataset.** Standardisation takes the
median of a pair's repeated measurements, so the deduplicated row has no date
at all. RT is therefore built from the pre-deduplication activity records, and
a pair's position in time is the earliest year among them.

**The leakage control is the whole point (K42).** The one serious hole in a
temporal split is that the same molecule-target pair can be measured in both
periods. A pair first reported in 2019 and measured again in 2023 is not a new
interaction for the model to find; it is a value the model has already seen,
dressed in a later date. So the rule is not "test on records after the cutoff"
but **"test on pairs whose first public reporting is after the cutoff"** --
and a pair fails that test on its earliest record, whatever its latest one
says. Without this, an RT score can come out *better* than a random split,
which makes the uncorrected version worse than having no temporal split at
all.

**It is a publication boundary, not an experimental one.** ChEMBL's year is
the year of the document a record is attached to, so the criterion is called
first *public reporting*. Measurements are published after they are made, by a
lag this data cannot see, so RT approximates the real time order rather than
reproducing it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

UNKNOWN_YEAR = -1


@dataclass
class TemporalSplit:
    """Per-row folds plus every count the report has to state."""

    fold: np.ndarray
    cutoff_year: int
    n_pairs_total: int
    n_pairs_test: int
    n_pairs_removed_by_leakage_control: int
    n_pairs_unknown_year: int
    n_rows: dict[str, int] = field(default_factory=dict)
    val_years: tuple[int, int] | None = None

    def as_dict(self) -> dict:
        return {
            "cutoff_year": self.cutoff_year,
            "n_pairs_total": self.n_pairs_total,
            "n_pairs_test": self.n_pairs_test,
            "n_pairs_removed_by_leakage_control": (
                self.n_pairs_removed_by_leakage_control
            ),
            "n_pairs_unknown_year": self.n_pairs_unknown_year,
            **{f"n_rows_{fold}": n for fold, n in self.n_rows.items()},
        }


def first_reporting_year(
    pair_key: pd.Series, record_year: pd.Series
) -> pd.Series:
    """Earliest known document year per pair; `UNKNOWN_YEAR` when none is known.

    Takes the minimum over *known* years only. A pair with one dated record
    from 1998 and ten undated ones is a 1998 pair -- treating the undated ones
    as missing would be right, but treating the pair as undated would throw
    away the one fact that places it in time.
    """
    years = pd.to_numeric(record_year, errors="coerce")
    frame = pd.DataFrame({"pair": pair_key.to_numpy(), "year": years.to_numpy()})
    earliest = frame.groupby("pair", sort=False)["year"].min()
    return earliest.fillna(UNKNOWN_YEAR).astype(np.int64)


def temporal_split(
    pair_of_row: np.ndarray,
    first_year: pd.Series,
    cutoff_year: int,
    val_fraction_of_train: float,
) -> TemporalSplit:
    """Split rows into train / val / test by each pair's first reporting year.

    * **test**: pairs first reported *after* the cutoff.
    * **val**: the most recent years *within* the training period, whole years
      at a time. A second temporal cut, so the ordering is train < val < test;
      a random validation fold would have been drawn from the whole training
      period and would not have measured anything temporal. Whole years are
      indivisible, so the realised fraction is approximate.
    * **train**: everything else, including every pair with no known year.

    A pair reported before the cutoff and measured again after it lands in
    train, which is the leakage control: it is counted in
    `n_pairs_removed_by_leakage_control` so the number is reported rather than
    inferred.
    """
    year_of_pair = first_year.to_dict()
    row_year = np.array(
        [year_of_pair.get(pair, UNKNOWN_YEAR) for pair in pair_of_row],
        dtype=np.int64,
    )

    fold = np.full(len(pair_of_row), "train", dtype=object)
    fold[row_year > cutoff_year] = "test"

    # Validation: the latest whole years inside the training period.
    trainable = (row_year <= cutoff_year) & (row_year != UNKNOWN_YEAR)
    val_years: tuple[int, int] | None = None
    if trainable.any() and val_fraction_of_train > 0:
        years, counts = np.unique(row_year[trainable], return_counts=True)
        wanted = trainable.sum() * val_fraction_of_train
        taken, chosen = 0, []
        for year, count in zip(years[::-1], counts[::-1]):
            if taken >= wanted:
                break
            chosen.append(int(year))
            taken += int(count)
        if chosen:
            fold[np.isin(row_year, chosen) & trainable] = "val"
            val_years = (min(chosen), max(chosen))

    pairs = pd.Series(pair_of_row)
    first_year_of_pair = pairs.map(year_of_pair).fillna(UNKNOWN_YEAR)
    distinct = pd.DataFrame(
        {"pair": pair_of_row, "year": first_year_of_pair.to_numpy()}
    ).drop_duplicates("pair")

    return TemporalSplit(
        fold=fold,
        cutoff_year=cutoff_year,
        n_pairs_total=len(distinct),
        n_pairs_test=int((distinct["year"] > cutoff_year).sum()),
        n_pairs_removed_by_leakage_control=0,   # filled in by the caller
        n_pairs_unknown_year=int((distinct["year"] == UNKNOWN_YEAR).sum()),
        n_rows={
            name: int((fold == name).sum()) for name in ("train", "val", "test")
        },
        val_years=val_years,
    )


def pairs_removed_by_leakage_control(
    pair_key: pd.Series, record_year: pd.Series, cutoff_year: int
) -> int:
    """Pairs with a record after the cutoff that are still not in the test set.

    The number K42 asks for: pairs that *look* like post-cutoff data because
    they were measured again, but whose first public reporting was earlier.
    Reported as a primary result, because it is the size of the hole the
    control closes -- and a reader cannot work it out from the fold counts.
    """
    years = pd.to_numeric(record_year, errors="coerce")
    frame = pd.DataFrame({"pair": pair_key.to_numpy(), "year": years.to_numpy()})
    grouped = frame.groupby("pair", sort=False)["year"].agg(["min", "max"])
    return int(((grouped["max"] > cutoff_year) & (grouped["min"] <= cutoff_year)).sum())
