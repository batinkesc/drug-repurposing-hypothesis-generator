"""Merging a partial rerun.

The claim being pinned is a destructive one: a rerun of a single regime must
not take the other regimes' rows with it. The old behaviour (a plain
`to_parquet`) would have passed every other test in the suite while quietly
deleting 60 of 65 rows.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from dti.runs import merge_runs

KEYS = ("regime", "seed", "model")


def table(rows) -> pd.DataFrame:
    return pd.DataFrame(
        [{"regime": r, "seed": s, "model": m, "rmse": v} for r, s, m, v in rows]
    )


def test_missing_file_just_returns_the_new_rows(tmp_path):
    new = table([("R1", 0, "M0", 1.0)])
    merged = merge_runs(tmp_path / "absent.parquet", new, KEYS)
    assert len(merged) == 1


def test_untouched_regimes_survive_a_partial_rerun(tmp_path):
    path = tmp_path / "runs.parquet"
    table([("R1", 0, "M0", 1.0), ("R3", 0, "M0", 2.0)]).to_parquet(path)

    merged = merge_runs(path, table([("R3", 0, "M0", 2.5)]), KEYS)

    assert len(merged) == 2
    assert merged.set_index("regime").loc["R1", "rmse"] == 1.0   # kept
    assert merged.set_index("regime").loc["R3", "rmse"] == 2.5   # replaced


def test_a_rerun_replaces_rather_than_duplicates(tmp_path):
    path = tmp_path / "runs.parquet"
    table([("R3", 0, "M0", 2.0)]).to_parquet(path)
    merged = merge_runs(path, table([("R3", 0, "M0", 2.5)]), KEYS)
    assert len(merged) == 1


def test_only_the_full_key_counts_as_the_same_run(tmp_path):
    """Same regime and model, different seed -- a different run, not a replacement."""
    path = tmp_path / "runs.parquet"
    table([("R3", 0, "M0", 2.0)]).to_parquet(path)
    merged = merge_runs(path, table([("R3", 1, "M0", 2.5)]), KEYS)
    assert len(merged) == 2


def test_a_new_column_does_not_erase_the_old_rows(tmp_path):
    """The actual reason this exists: adding the RMSE variants to R3 alone."""
    path = tmp_path / "runs.parquet"
    table([("R1", 0, "M0", 1.0)]).to_parquet(path)

    new = table([("R3", 0, "M0", 2.0)])
    new["rmse_mean_shifted"] = 1.8
    merged = merge_runs(path, new, KEYS)

    assert len(merged) == 2
    by_regime = merged.set_index("regime")
    assert by_regime.loc["R3", "rmse_mean_shifted"] == 1.8
    assert np.isnan(by_regime.loc["R1", "rmse_mean_shifted"])


def test_a_table_without_the_key_columns_is_refused(tmp_path):
    """Rather than merging on a guess and writing a wrong table."""
    path = tmp_path / "runs.parquet"
    pd.DataFrame([{"regime": "R1", "rmse": 1.0}]).to_parquet(path)
    with pytest.raises(ValueError, match="refusing to merge"):
        merge_runs(path, table([("R1", 0, "M0", 1.0)]), KEYS)
