"""Stage 8 diagnostics: what is the model actually reading?

K59-K61 established *how well* the models do. These answer *why*, by taking a
fitted model and lying to it about one side of each pair.

**The substitution tests.** Replace one half of every evaluation pair with a
different entity and predict again with the same weights. What the error does
says what the model was using:

* **D3, protein swapped within family** -- the pair now names a different
  protein from the same family. If the error barely moves, the model learnt a
  family-level signature, not target-specific information. This is the only
  cheap test that answers "does it read *which* protein", and it is why the
  design document keeps it after cutting the rest.
* **Protein swapped globally** -- the reference scale for the one above. A
  within-family swap that costs nothing is only damning if a global swap costs
  something; if neither costs anything, the protein tower is being ignored
  altogether, which is a different finding.
* **Molecule swapped globally** -- the mirror test, and the design document's
  mandatory specificity smoke test. Named a smoke test on purpose: the absence
  of a measurement is not evidence of non-binding (K52's logic), so this
  cannot establish specificity. It can only fail loudly.

Substitution is exact rather than rejection-sampled: each row's entity is
replaced by the one sitting `offset` places further along its pool, with
`offset` drawn uniformly from 1..n-1. That is uniform over the other members
and **cannot return the original**, which rejection sampling only achieves in
expectation.

**D5, the target prior.** `between_group_share` asks what fraction of the
variance in a set of values sits *between* targets rather than within them.
Computed on the predictions and on the truth, it gives the comparison that
matters: a model whose predictions are 95% between-target when reality is 60%
between-target has learnt the target prior and little else. The absolute
number alone would say nothing, because some of that structure is real.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def substitute(
    entities: np.ndarray,
    entity_group: np.ndarray | None,
    rng: np.random.Generator,
) -> np.ndarray:
    """Replace every row's entity with a *different* one from the same group.

    `entities` is one entity id per row; `entity_group` is one group id per
    entity (not per row). `None` puts every entity in a single pool, which is
    the global swap.

    Returns one replacement per row. A group with fewer than two members has
    no replacement to offer and is an error rather than a silent no-op -- a
    no-op would look like a model that survived the swap.
    """
    entities = np.asarray(entities)
    n_entities = int(entities.max()) + 1 if entity_group is None else len(entity_group)
    if entity_group is None:
        entity_group = np.zeros(n_entities, dtype=np.int64)

    out = np.empty_like(entities)
    row_group = entity_group[entities]

    for group in np.unique(row_group):
        pool = np.flatnonzero(entity_group == group)
        if len(pool) < 2:
            raise ValueError(
                f"group {group!r} has {len(pool)} member(s); nothing to swap with"
            )
        # Position of each pool member, so a row can be moved along the pool.
        position = np.full(n_entities, -1, dtype=np.int64)
        position[pool] = np.arange(len(pool))

        rows = np.flatnonzero(row_group == group)
        offset = rng.integers(1, len(pool), size=len(rows))
        out[rows] = pool[(position[entities[rows]] + offset) % len(pool)]

    return out


@dataclass(frozen=True)
class VarianceSplit:
    """How much of a set of values varies between groups rather than within."""

    between_share: float
    within_sd: float
    total_sd: float

    def as_dict(self, prefix: str) -> dict[str, float]:
        return {
            f"{prefix}_between_share": self.between_share,
            f"{prefix}_within_sd": self.within_sd,
            f"{prefix}_total_sd": self.total_sd,
        }


def between_group_share(values: np.ndarray, groups: np.ndarray) -> VarianceSplit:
    """Fraction of the variance in `values` that sits between groups.

    One minus the within-group sum of squares over the total: the intraclass
    correlation of `values` with respect to `groups`. 1.0 means the value is
    a function of the group alone -- for predictions grouped by target, that
    is a model that has collapsed onto the target prior.

    Groups of size one contribute nothing to the within-group sum, so a split
    whose groups are nearly all singletons reads as ~1.0 for any values at
    all. Callers that can hit that case must say so; the regimes this runs on
    (R1, R3) have hundreds of rows per target.
    """
    values = np.asarray(values, dtype=np.float64)
    groups = np.asarray(groups)
    if values.size == 0:
        nan = float("nan")
        return VarianceSplit(nan, nan, nan)

    total_ss = float(((values - values.mean()) ** 2).sum())

    order = np.argsort(groups, kind="stable")
    sorted_groups, sorted_values = groups[order], values[order]
    _, starts = np.unique(sorted_groups, return_index=True)
    counts = np.diff(np.append(starts, len(sorted_values)))
    sums = np.add.reduceat(sorted_values, starts)
    means = sums / counts
    within_ss = float(((sorted_values - np.repeat(means, counts)) ** 2).sum())

    return VarianceSplit(
        between_share=1.0 - within_ss / total_ss if total_ss > 0 else float("nan"),
        within_sd=float(np.sqrt(within_ss / len(values))),
        total_sd=float(np.sqrt(total_ss / len(values))),
    )


SUBSTITUTIONS = ("protein_within_family", "protein_global", "molecule_global")

EXCLUDED = -1   # a pool a substitution is never allowed to draw from


def swap_pools(kind: str, family: np.ndarray, present: np.ndarray) -> np.ndarray:
    """Which entities a substitution may draw from, as a group label per entity.

    Two rules, and both matter for the result to mean anything.

    **Only entities the evaluation fold actually contains.** In R3 the
    evaluation fold holds 87 targets the model never trained on while the other
    478 were trained on; drawing a replacement from all 565 would sometimes
    swap in a *memorised* target, and the error would rise because the model
    confidently predicted a profile it had learnt -- not because it noticed the
    protein changed. Restricting the pool keeps the swap inside the same
    difficulty class.

    **The same restriction for both protein swaps.** The within-family and
    global swaps are comparable only if they draw from the same universe and
    differ solely in how wide it is.
    """
    if kind == "protein_within_family":
        return np.where(present, family, EXCLUDED)
    if kind in ("protein_global", "molecule_global"):
        return np.where(present, 0, EXCLUDED)
    raise ValueError(f"unknown substitution {kind!r}")


def substituted_indices(
    compound_index: np.ndarray,
    target_index: np.ndarray,
    family: np.ndarray,
    present_molecules: np.ndarray,
    present_targets: np.ndarray,
    kind: str,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """`(usable rows mask, molecule rows, protein rows)` for one substitution.

    A group with a single member has no replacement to offer -- an evaluation
    fold can easily contain exactly one ion-channel target -- so those rows are
    dropped and the mask reports how many. Dropping them is the only honest
    option: keeping them unswapped would dilute the measured effect toward
    zero, which is the direction that exonerates the model.

    The seed is offset per substitution kind so the three tests do not share a
    permutation; otherwise the within-family and global protein swaps would
    pick correlated replacements and their difference would be harder to read.
    """
    rng = np.random.default_rng(seed * 1000 + SUBSTITUTIONS.index(kind))
    molecule_axis = kind == "molecule_global"
    entities = compound_index if molecule_axis else target_index
    present = present_molecules if molecule_axis else present_targets
    groups = swap_pools(kind, family, present)

    labelled = groups[groups != EXCLUDED]
    sizes = np.bincount(labelled, minlength=int(labelled.max()) + 1)
    usable = np.where(
        groups[entities] == EXCLUDED, False, sizes[np.maximum(groups[entities], 0)] >= 2
    )

    swapped = entities.copy()
    if usable.any():
        swapped[usable] = substitute(entities[usable], groups, rng)
    if molecule_axis:
        return usable, swapped, target_index
    return usable, compound_index, swapped
