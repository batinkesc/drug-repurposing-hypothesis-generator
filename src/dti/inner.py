"""The inner early-stopping split: which training rows M1 fits on, which it stops on.

Torch-free on purpose. M1 is the only model that early-stops, but since K68
M0 also has to be fitted on **exactly** M1's fitting rows in one place -- R4's
test layer -- and `08_m0.py` should not need torch to know what those rows
are. Both scripts call the same function here with the same arguments, so the
two fitting sets cannot drift apart.

The rule every grouping follows: **the inner split mirrors how the fold being
scored was built.** For validation that is the `inner_grouping` table in the
config. For the test layer it is the same table with `inner_grouping_test`
laid over it, and the one entry there is R4: its validation fold is random
rows from the training families, but its test fold is a whole family, so its
test-time stopping set is a whole training family (K68).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


def inner_split(
    rows: np.ndarray,
    groups: np.ndarray | None,
    fraction: float,
    seed: int,
    mode: str = "grouped",
) -> tuple[np.ndarray, np.ndarray]:
    """Split training rows into a fitting set and an early-stopping set.

    `groups` holds one group id per row; whole groups go to one side or the
    other, so the stopping set contains compounds or targets the fitted model
    has not seen. `None` means split rows at random, which is only correct for
    R1, where the outer split is random too.

    `mode="trailing"` reads `groups` as an **ordered** key and holds out the
    highest values rather than a random selection. That is what RT needs: its
    validation fold is the latest years of the training period, so the
    stopping set has to be the latest years of the fitting period -- a third
    temporal cut, giving fit < stop < val < test. A random inner split would
    stop the model when it stopped improving on the same period it trains on,
    which is the error K61 found in R4, and the report's `iç−doğ` self-check
    would show it again.

    `mode="one_group"` holds out **exactly one** group, drawn with
    `default_rng(seed)`, and ignores `fraction`. That is R4's test layer
    (K68): one training family is the stopping set. It cannot be `grouped`
    with a fraction, because `grouped` keeps taking groups until the fraction
    is met, and a training family smaller than a tenth of the rows (nuclear
    receptors are) would then pull a second family in with it -- leaving M1
    on two families for some seeds and three for others. The realised
    stopping fraction is roughly a quarter, not a tenth; K68 records that as
    the accepted deviation.

    Groups are taken until the target row fraction is reached, so the realised
    fraction is approximate -- group sizes are very uneven and forcing an exact
    fraction would mean splitting a group across both sides, which is the one
    thing this must not do.
    """
    rng = np.random.default_rng(seed)
    if mode == "trailing":
        if groups is None:
            raise ValueError("trailing mode needs an ordered key")
        row_keys = groups[rows]
        keys, counts = np.unique(row_keys, return_counts=True)
        wanted = len(rows) * fraction
        taken, held = 0, []
        for key, count in zip(keys[::-1], counts[::-1]):
            if taken >= wanted:
                break
            held.append(key)
            taken += int(count)
        if not held:
            raise ValueError("no key values held out; is the fraction zero?")
        in_stop = np.isin(row_keys, held)
        return rows[~in_stop], rows[in_stop]

    if mode not in ("grouped", "random", "one_group"):
        raise ValueError(f"unknown inner split mode {mode!r}")

    if groups is None:
        if mode == "one_group":
            raise ValueError("one_group mode needs a group per row")
        shuffled = rng.permutation(rows)
        cut = max(1, int(round(len(rows) * fraction)))
        return shuffled[cut:], shuffled[:cut]

    row_groups = groups[rows]
    unique, counts = np.unique(row_groups, return_counts=True)
    if len(unique) < 2:
        raise ValueError("need at least two groups to hold one out")

    if mode == "one_group":
        held_out = unique[rng.integers(len(unique))]
        in_stop = row_groups == held_out
        return rows[~in_stop], rows[in_stop]

    sizes = {int(g): int(c) for g, c in zip(unique, counts)}
    shuffled = rng.permutation(unique)
    wanted = len(rows) * fraction
    held: list[int] = []
    taken = 0
    for group in shuffled:
        if taken >= wanted:
            break
        held.append(int(group))
        taken += sizes[int(group)]

    in_stop = np.isin(row_groups, held)
    return rows[~in_stop], rows[in_stop]


# Each inner grouping and the `inner_split` mode it implies. One table, used
# by every script that fits M1: `09_m1.py` gained "temporal" for RT and
# `10_diagnostics.py` did not, which crashed with a KeyError only once RT was
# diagnosed -- the third time duplicated orchestration has drifted in this
# project.
INNER_MODES = {
    "random": "random",
    "compound": "grouped",
    "target": "grouped",
    "temporal": "trailing",
    "family": "one_group",
}


def grouping_for(regime: str, mapping: dict) -> str:
    """Which inner grouping this regime uses, matched on the longest prefix.

    `R4a_gpcr` and `R4b_protease` both pick up the `R4` rule. An unconfigured
    regime raises rather than falling through to a random split -- the one
    failure mode that would quietly undo a regime's design.
    """
    for prefix in sorted(mapping, key=len, reverse=True):
        if regime.startswith(prefix):
            return mapping[prefix]
    raise KeyError(
        f"no inner grouping configured for regime {regime!r}; add it to "
        "models.m1_frozen_lm.head.inner_grouping"
    )


def inner_grouping_for(regime: str, head: dict, fold: str) -> str:
    """The inner grouping for `regime` when the scored fold is `fold`.

    Validation reads `inner_grouping`. The test layer reads
    `inner_grouping_test` first and falls back to `inner_grouping` for any
    regime it does not name -- R1-R3 build their validation and test folds
    the same way, so their stopping sets do not change. R4 is the exception
    and the reason the override exists (K68).
    """
    if fold not in ("val", "test"):
        raise ValueError(f"unknown fold {fold!r}")
    if fold == "test":
        overrides = head.get("inner_grouping_test") or {}
        if any(regime.startswith(prefix) for prefix in overrides):
            return grouping_for(regime, overrides)
    return grouping_for(regime, head["inner_grouping"])


def family_codes(families: np.ndarray) -> np.ndarray:
    """Integer code per row, in sorted order of the family names.

    Sorted, so the code a family gets -- and therefore which family
    `default_rng(seed)` draws -- does not depend on the order rows happen to
    be in.
    """
    _, codes = np.unique(np.asarray(families).astype(str), return_inverse=True)
    return codes.astype(np.int64)


def row_groups(
    interim: Path,
    compound_index: np.ndarray,
    target_index: np.ndarray,
    families: np.ndarray | None = None,
) -> dict[str, np.ndarray | None]:
    """Per-row group ids for every inner grouping the config can name.

    The compound and target cluster files are the same ones the splits
    themselves were built from, so the inner split groups rows exactly the way
    the outer split did rather than by a second, almost-identical clustering.
    `temporal` is RT's first-reporting year and is absent until
    `11_rt_split.py` has run. `family` is the dataset's own family label,
    the same column `split_r4a` holds a family out by; `None` unless given.
    """
    years = Path(interim) / "rt_row_years.npy"
    return {
        "random": None,
        "compound": np.load(Path(interim) / "compound_clusters.npy")[compound_index],
        "target": np.load(Path(interim) / "target_clusters.npy")[target_index],
        "temporal": np.load(years) if years.exists() else None,
        "family": None if families is None else family_codes(families),
    }


def stopping_split(
    train_rows: np.ndarray,
    groups: dict[str, np.ndarray | None],
    grouping: str,
    head: dict,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    """(fitting rows, stopping rows) for one split -- the one place this is set.

    `fusion.fit_for_split` makes exactly this call, and `08_m0.py` makes it to
    fit the matched M0 of K68. A grouping that needs a key the caller did not
    provide is refused rather than silently becoming a random split.
    """
    mode = INNER_MODES[grouping]
    key = groups.get(grouping) if grouping != "random" else None
    if mode != "random" and key is None:
        raise ValueError(
            f"inner grouping {grouping!r} needs per-row groups, none were given"
        )
    return inner_split(train_rows, key, head["inner_val_fraction"], seed, mode=mode)
