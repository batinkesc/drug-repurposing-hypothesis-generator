"""K68: R4's test-layer stopping set, and the M0 refit that shares it.

Three claims are pinned here, each of which would fail silently:

* the stopping set on R4's test layer is **exactly one** whole training family
  -- not "families until a tenth of the rows", which would quietly pull in a
  second family whenever the first one drawn is small;
* validation keeps its own grouping (R4 val is random rows, K61), so the
  override touches the test layer only;
* the matched M0 in `08_m0.py` fits on **the same rows** M1 fits on. If the two
  drifted, "paired" would be a label on an unpaired comparison.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from dti.config import load_config
from dti.inner import (
    INNER_MODES,
    family_codes,
    inner_grouping_for,
    inner_split,
    row_groups,
    stopping_split,
)
from dti.splits import split_r4a

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load_script(name: str):
    """Scripts start with a digit, so they are loaded by path."""
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), SCRIPTS / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def toy_families(sizes: dict[str, int]) -> np.ndarray:
    return np.concatenate([np.full(n, name, dtype=object) for name, n in sizes.items()])


# Five families with realistic proportions: nuclear receptors are a few
# percent of the rows, kinases about half.
SIZES = {
    "gpcr": 260,
    "ion_channel": 80,
    "kinase": 480,
    "nuclear_receptor": 45,
    "protease": 135,
}


# --------------------------------------------------------------------------
# inner_split(mode="one_group")
# --------------------------------------------------------------------------


def test_one_group_holds_out_exactly_one_whole_group():
    families = toy_families(SIZES)
    codes = family_codes(families)
    rows = np.arange(len(families))
    for seed in range(20):
        fit, stop = inner_split(rows, codes, 0.1, seed, mode="one_group")
        assert len(np.unique(codes[stop])) == 1
        held = codes[stop][0]
        # whole: every row of that group is in the stopping set
        assert set(stop) == set(rows[codes == held])
        assert not set(fit) & set(stop)
        assert len(fit) + len(stop) == len(rows)


def test_one_group_does_not_top_up_a_small_family():
    """The reason `grouped` is not used: with a tenth as the target, drawing
    the nuclear receptors first (4.5% here) would make `grouped` take a second
    family as well."""
    families = toy_families(SIZES)
    codes = family_codes(families)
    rows = np.arange(len(families))
    nr = int(np.flatnonzero(np.unique(families.astype(str)) == "nuclear_receptor")[0])

    picked_small = False
    grouped_took_two = False
    for seed in range(50):
        _, stop = inner_split(rows, codes, 0.1, seed, mode="one_group")
        assert len(np.unique(codes[stop])) == 1
        if codes[stop][0] == nr:
            picked_small = True
            assert len(stop) == SIZES["nuclear_receptor"]
        _, grouped_stop = inner_split(rows, codes, 0.1, seed, mode="grouped")
        grouped_took_two |= len(np.unique(codes[grouped_stop])) > 1
    assert picked_small, "no seed in 0-49 drew the small family; widen the range"
    # The hazard is real: `grouped` does take a second family for some seeds.
    assert grouped_took_two


def test_one_group_is_fixed_by_the_seed_and_ignores_the_fraction():
    codes = family_codes(toy_families(SIZES))
    rows = np.arange(len(codes))
    a = inner_split(rows, codes, 0.1, 3, mode="one_group")
    b = inner_split(rows, codes, 0.9, 3, mode="one_group")
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_one_group_varies_across_the_five_seeds():
    """Seeds 0-4 are the bölme seeds; if they all stopped on the same family
    the "5 tohum" in the tables would be one stopping choice repeated."""
    codes = family_codes(toy_families(SIZES))
    rows = np.arange(len(codes))
    held = {
        int(codes[inner_split(rows, codes, 0.1, seed, mode="one_group")[1][0]])
        for seed in range(5)
    }
    assert len(held) > 1


def test_one_group_needs_groups_and_at_least_two_of_them():
    with pytest.raises(ValueError, match="needs a group per row"):
        inner_split(np.arange(10), None, 0.1, 0, mode="one_group")
    with pytest.raises(ValueError, match="at least two groups"):
        inner_split(np.arange(10), np.zeros(10, dtype=int), 0.1, 0, mode="one_group")


def test_the_stopping_family_is_never_the_outer_held_out_family():
    """It cannot be by construction -- the outer family has no training rows --
    but this is the property the whole decision rests on, so it is checked
    through the real split builder."""
    families = toy_families(SIZES)
    codes = family_codes(families)
    for held_out in SIZES:
        for seed in range(5):
            split = split_r4a(families, held_out, seed, val_fraction=0.1)
            fit, stop = inner_split(split.train, codes, 0.1, seed, mode="one_group")
            stop_names = set(families[stop])
            assert len(stop_names) == 1
            assert held_out not in stop_names
            assert held_out not in set(families[fit])
            # three families left to fit on
            assert len(set(families[fit])) == 3


# --------------------------------------------------------------------------
# Which grouping applies on which layer
# --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def head():
    return load_config()["models"]["m1_frozen_lm"]["head"]


def test_r4_test_layer_stops_on_a_family(head):
    for regime in ("R4a_gpcr", "R4b_kinase", "R4a_nuclear_receptor"):
        assert inner_grouping_for(regime, head, "test") == "family"


def test_r4_validation_layer_is_unchanged(head):
    """K61's fix stays: R4's validation fold is random training rows."""
    assert inner_grouping_for("R4a_gpcr", head, "val") == "random"
    assert inner_grouping_for("R4b_gpcr", head, "val") == "random"


def test_other_regimes_keep_their_grouping_on_the_test_layer(head):
    for regime in ("R1", "R2", "R3", "RT", "D6"):
        assert inner_grouping_for(regime, head, "test") == inner_grouping_for(
            regime, head, "val"
        )


def test_an_unknown_fold_is_refused(head):
    with pytest.raises(ValueError, match="unknown fold"):
        inner_grouping_for("R1", head, "train")


def test_every_test_layer_grouping_has_a_mode(head):
    unknown = set((head.get("inner_grouping_test") or {}).values()) - set(INNER_MODES)
    assert not unknown


# --------------------------------------------------------------------------
# Group keys
# --------------------------------------------------------------------------


def test_family_codes_follow_sorted_names_not_row_order():
    a = family_codes(np.array(["protease", "gpcr", "kinase", "gpcr"], dtype=object))
    b = family_codes(np.array(["gpcr", "kinase", "protease"], dtype=object))
    assert list(a) == [2, 0, 1, 0]
    assert list(b) == [0, 1, 2]


def test_row_groups_builds_every_key(tmp_path):
    """Synthetic cluster files, so the test does not depend on the pipeline
    having run on this machine. RT's year file is absent on purpose."""
    np.save(tmp_path / "compound_clusters.npy", np.array([5, 6, 7]))
    np.save(tmp_path / "target_clusters.npy", np.array([8, 9]))
    groups = row_groups(
        tmp_path,
        np.array([0, 2]),
        np.array([1, 1]),
        families=np.array(["kinase", "gpcr"], dtype=object),
    )
    assert set(groups) == {"random", "compound", "target", "temporal", "family"}
    assert groups["random"] is None and groups["temporal"] is None
    assert list(groups["compound"]) == [5, 7]
    assert list(groups["target"]) == [9, 9]
    assert list(groups["family"]) == [1, 0]


def test_row_groups_without_families_has_no_family_key(tmp_path):
    np.save(tmp_path / "compound_clusters.npy", np.array([0]))
    np.save(tmp_path / "target_clusters.npy", np.array([0]))
    assert row_groups(tmp_path, np.array([0]), np.array([0]))["family"] is None


def test_stopping_split_refuses_a_missing_key(head):
    with pytest.raises(ValueError, match="needs per-row groups"):
        stopping_split(np.arange(10), {"family": None}, "family", head, 0)


def test_stopping_split_random_needs_no_key(head):
    fit, stop = stopping_split(np.arange(100), {}, "random", head, 0)
    assert len(stop) == 10 and len(fit) == 90


# --------------------------------------------------------------------------
# M0 is refitted on M1's rows
# --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def m0_script():
    return load_script("08_m0.py")


def test_matched_m0_fits_on_exactly_m1s_rows(m0_script, head):
    """The pairing claim. `09_m1.py` computes its rows with
    `stopping_split(train, row_groups(..., families=...), grouping, head, seed)`;
    `08_m0.py` must land on the same arrays."""
    families = toy_families(SIZES)
    for held_out in ("gpcr", "kinase"):
        for seed in range(5):
            split = split_r4a(families, held_out, seed, val_fraction=0.1)
            regime = f"R4a_{held_out}"

            grouping = inner_grouping_for(regime, head, "test")
            m1_groups = {"random": None, "family": family_codes(families)}
            m1_fit, m1_stop = stopping_split(split.train, m1_groups, grouping, head, seed)

            m0_fit, m0_stop, m0_grouping = m0_script.matched_fit_rows(
                regime, "test", seed, split.train, families, head
            )
            assert m0_grouping == grouping == "family"
            assert np.array_equal(m0_fit, m1_fit)
            assert np.array_equal(m0_stop, m1_stop)


def test_matched_refit_applies_to_r4_test_only(m0_script):
    settings = load_config()["models"]["m0_classical"]
    assert m0_script.needs_matched_refit("R4a_gpcr", "test", settings)
    assert m0_script.needs_matched_refit("R4b_protease", "test", settings)
    assert not m0_script.needs_matched_refit("R4a_gpcr", "val", settings)
    for regime in ("R1", "R2", "R3"):
        assert not m0_script.needs_matched_refit(regime, "test", settings)


def test_matched_refit_settings_are_not_passed_to_lightgbm():
    """`matched_refit` sits next to `params`, not inside it; LightGBM would
    warn on an unknown key and the run log would bury the warning."""
    settings = load_config()["models"]["m0_classical"]
    assert "matched_refit" not in settings["params"]


def test_fit_for_split_uses_the_rows_it_is_given(head):
    """`09_m1.py` hands `fit_for_split` the rows from `stopping_split`; the
    head must train on those and not recompute its own."""
    import torch

    from dti.fusion import fit_for_split

    rng = np.random.default_rng(0)
    n = 200
    families = toy_families({"a": 60, "b": 70, "c": 70})
    compound_index = np.arange(n)
    target_index = np.arange(n) % 10
    molecule_table = rng.normal(size=(n, 4)).astype(np.float32)
    protein_table = rng.normal(size=(10, 3)).astype(np.float32)
    y = torch.as_tensor(rng.normal(size=n), dtype=torch.float32)
    train = np.arange(n)
    fit_rows, stop_rows = stopping_split(
        train, {"family": family_codes(families)}, "family", head, 1
    )
    small = {**head, "hidden_sizes": [4], "epochs": 2, "batch_size_train": 64}
    result, _, _ = fit_for_split(
        molecule_table=molecule_table,
        protein_table=protein_table,
        compound_index=compound_index,
        target_index=target_index,
        y=y,
        compound_device=torch.as_tensor(compound_index),
        target_device=torch.as_tensor(target_index),
        train_rows=train,
        groups=None,
        head=small,
        seed=1,
        device=torch.device("cpu"),
        split_rows=(fit_rows, stop_rows),
    )
    assert result.n_fit == len(fit_rows)
    assert result.n_stop == len(stop_rows)
    assert result.n_stop in (60, 70)


# --------------------------------------------------------------------------
# Reports keep M0 and M0_matched apart
# --------------------------------------------------------------------------


def runs_table(rows):
    return pd.DataFrame(rows, columns=["regime", "seed", "model", "rmse", "stop_family"])


def test_m0_report_main_table_excludes_the_matched_rows(m0_script):
    runs = runs_table(
        [
            ("R4a_gpcr", 0, "M0", 1.0, None),
            ("R4a_gpcr", 0, "M0_matched", 1.2, "kinase"),
            ("R4a_gpcr", 1, "M0", 1.1, None),
            ("R4a_gpcr", 1, "M0_matched", 1.0, "protease"),
        ]
    )
    section = "\n".join(m0_script.matched_section(runs))
    assert "R4a_gpcr | 1.050 | 1.100 |" in section
    assert "+0.050 (1/2)" in section
    assert "kinase, protease" in section


def test_m0_report_has_no_matched_section_without_matched_rows(m0_script):
    runs = runs_table([("R1", 0, "M0", 1.0, None)])
    assert m0_script.matched_section(runs) == []


@pytest.fixture(scope="module")
def m1_script():
    return load_script("09_m1.py")


def test_m1_report_compares_against_both_m0s(m1_script):
    m0_all = runs_table(
        [
            ("R4a_gpcr", 0, "M0", 1.0, None),
            ("R4a_gpcr", 0, "M0_matched", 1.3, "kinase"),
        ]
    )
    plain, matched = m1_script.split_m0(m0_all)
    assert list(plain["model"]) == ["M0"]
    assert list(matched["model"]) == ["M0_matched"]

    m1 = runs_table([("R4a_gpcr", 0, "M1", 1.2, "kinase")])
    section = "\n".join(m1_script.matched_section(m1, matched, plain))
    # M1 1.2 vs three-family M0 1.3: M1 ahead by 0.1, paired
    assert "| R4a_gpcr | 1.200 | 1.300 | 1.000 | **-0.100** (1/1) | +0.200 (0/1) | kinase |" in section


def test_m1_split_m0_passes_old_files_through(m1_script):
    old = pd.DataFrame({"regime": ["R1"], "seed": [0], "rmse": [1.0]})
    plain, matched = m1_script.split_m0(old)
    assert plain is old and matched is None


def test_grouping_summary_reads_the_config(m1_script, head):
    """The helper was deleted while its call site stayed (93c89be), so the M1
    report could not be written; this calls it on the real config."""
    assert "R4'te bütün bir eğitim ailesi" in m1_script.grouping_summary(
        head["inner_grouping_test"]
    )
    summary = m1_script.grouping_summary(head["inner_grouping"])
    assert "R3'te hedef kümeleri" in summary
    assert "RT'de en son yıllar" in summary
