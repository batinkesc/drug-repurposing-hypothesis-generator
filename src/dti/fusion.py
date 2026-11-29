"""M1: frozen language-model embeddings with a shallow fusion head.

Both towers stay frozen. The only thing that learns is a small MLP over the
concatenation of one molecule vector and one protein vector, which means M1
asks exactly one question: **do these two pretrained representations, as they
are, contain enough to predict binding affinity -- and in particular, enough
about a protein the model has never been trained on?**

Three things in here are decisions rather than mechanics.

**1. Per-dimension standardisation, fitted on training rows only.**
The two towers come out on different scales, and not by a little:

    molecule (mean pooling)   |v| median  9.67   per-dim std median 0.188
    protein  (mean pooling)   |v| median  5.32   per-dim std median 0.057

A single shared first layer over the raw concatenation would therefore start
with the molecule side worth roughly three times the protein side per
dimension, before seeing any data. Worse, the protein tower has one dimension
with std 1.56 -- 27 times its own median -- which would dominate the protein
half on its own. Standardising per dimension removes both artefacts.

The statistics are computed over the **training rows**, with a row's target
counted once per measurement. Two reasons it must be the rows and not the
tables: a target held out of training must not contribute to the mean that
scales the model's inputs (that is leakage, and in R3 it would be leakage
about precisely the targets the regime exists to hide), and the model sees
rows, so the distribution it should be centred on is the row distribution.
`tests/test_fusion.py` pins this -- it is the kind of mistake that makes the
numbers slightly better and nothing crash.

**2. Early stopping uses a split carved out of training, grouped the way the
regime is grouped.** Stopping on the regime's own validation set would score
the model on the data that chose it, and would hand M1 an advantage that
B1-B3 and M0 never had. So a tenth of the training rows are held back, and
they are held back **by group**: compound clusters in R2, target clusters in
R3 and R4, random rows in R1.

The grouping matters more than it looks. With a random inner split in R3, the
inner set would contain the same targets as training, so it would keep
improving long after the model had started winning by memorising targets --
early stopping would select the most memorising model available, in the one
regime where memorising is the failure being measured. The grouped inner
split asks the same question the regime asks.

R4 is an approximation, stated as one: its outer split holds out a family, and
the matching inner split would have to hold out a second family -- leaving M1
trained on three families while M0 and the baselines had four. Target clusters
within the training families are the closest signal that does not handicap M1.

**3. Nothing is tuned.** Widths, dropout, learning rate, batch size and the
patience come from `config.yaml` and were fixed before this ran, exactly as
M0's were, so the comparison is between two untuned models. The pooling is
`mean` because the config said so in advance, not because it scored better --
`cls` sits on disk unused.

One asymmetry is left and worth naming: M1 gets to choose *when to stop* on
an inner set, and M0's 600 trees were simply fixed. The inner set is not the
scoring set, so this is not leakage, but it is a degree of freedom M0 did not
have. If M1 wins narrowly, the matched rematch is M0 with LightGBM early
stopping on the same inner split.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch
from torch import nn

# A dimension that does not vary among the training rows carries no
# information; dividing by its (zero) spread would produce NaN, so it is left
# centred at zero instead.
STANDARDISE_EPS = 1e-6

# Rows of the lookup table promoted to float64 at a time. 20,000 x 1,280
# float64 is 205 MB of scratch; the whole molecule table at once would be
# 584 MB, for statistics that do not need it.
STATISTICS_BLOCK = 20_000


def _blocks(table: np.ndarray, counts: np.ndarray):
    """Yield (float64 block, its weights), skipping stretches nothing uses."""
    for start in range(0, len(table), STATISTICS_BLOCK):
        stop = min(start + STATISTICS_BLOCK, len(table))
        weight = counts[start:stop]
        if not weight.any():
            continue
        yield table[start:stop].astype(np.float64), weight


@dataclass(frozen=True)
class Standardiser:
    """Per-dimension mean and spread, measured on a chosen set of rows."""

    mean: np.ndarray
    std: np.ndarray

    @classmethod
    def fit(cls, table: np.ndarray, rows: np.ndarray) -> "Standardiser":
        """Statistics of `table[rows]` -- repeats included, by design.

        `rows` indexes into `table` once per dataset measurement, so a target
        with ten thousand measurements weighs ten thousand times a target with
        one. That is the distribution the model is trained on.

        Computed as a weighted statistic over the table's own rows rather than
        over the gathered copy, which is the same number by construction and
        the only version that fits: gathering 200,000 protein rows at 1,280
        float64 columns would ask for 2 GB of scratch, while the table it is
        gathered from has 565 rows. Two passes rather than the
        `E[x^2] - E[x]^2` shortcut, because the shortcut subtracts two nearly
        equal numbers when a dimension's spread is small next to its mean --
        which is what these dimensions look like.
        """
        if len(rows) == 0:
            raise ValueError("cannot standardise on zero rows")
        counts = np.bincount(rows, minlength=len(table)).astype(np.float64)
        total = counts.sum()

        weighted = np.zeros(table.shape[1], dtype=np.float64)
        for block, weight in _blocks(table, counts):
            weighted += weight @ block
        mean = weighted / total

        variance = np.zeros(table.shape[1], dtype=np.float64)
        for block, weight in _blocks(table, counts):
            variance += weight @ (block - mean) ** 2
        std = np.sqrt(variance / total)

        std = np.where(std > STANDARDISE_EPS, std, 1.0)
        return cls(mean=mean.astype(np.float32), std=std.astype(np.float32))

    def apply(self, table: np.ndarray) -> np.ndarray:
        """Standardise a whole lookup table once, before training.

        Applied to the table rather than per batch: the tables are small enough
        to hold standardised copies, and doing it once keeps the per-batch work
        down to an index and a concatenation.
        """
        return ((table.astype(np.float32) - self.mean) / self.std).astype(np.float32)


class FusionHead(nn.Module):
    """Linear -> ReLU -> Dropout stack over the concatenated pair, then a scalar.

    Shallow on purpose. A deeper head would blur what is being tested: the
    question is what the frozen representations already contain, not what a
    large network can extract from them given enough capacity.
    """

    def __init__(
        self,
        n_molecule: int,
        n_protein: int,
        hidden_sizes: list[int],
        dropout: float,
    ) -> None:
        super().__init__()
        layers: list[nn.Module] = []
        width = n_molecule + n_protein
        for size in hidden_sizes:
            layers += [nn.Linear(width, size), nn.ReLU(), nn.Dropout(dropout)]
            width = size
        layers.append(nn.Linear(width, 1))
        self.net = nn.Sequential(*layers)

    def forward(self, molecule: torch.Tensor, protein: torch.Tensor) -> torch.Tensor:
        return self.net(torch.cat([molecule, protein], dim=1)).squeeze(-1)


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

    if mode not in ("grouped", "random"):
        raise ValueError(f"unknown inner split mode {mode!r}")

    if groups is None:
        shuffled = rng.permutation(rows)
        cut = max(1, int(round(len(rows) * fraction)))
        return shuffled[cut:], shuffled[:cut]

    row_groups = groups[rows]
    unique, counts = np.unique(row_groups, return_counts=True)
    if len(unique) < 2:
        raise ValueError("need at least two groups to hold one out")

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


@dataclass
class TrainResult:
    """The fitted head plus what the fit did, for the report to quote."""

    model: FusionHead
    best_epoch: int
    best_inner_rmse: float
    epochs_run: int
    n_fit: int
    n_stop: int


def _batched_rmse(
    model: FusionHead,
    molecule: torch.Tensor,
    protein: torch.Tensor,
    compound_index: torch.Tensor,
    target_index: torch.Tensor,
    y: torch.Tensor,
    rows: torch.Tensor,
    batch_size: int,
) -> float:
    model.eval()
    total = 0.0
    with torch.no_grad():
        for start in range(0, len(rows), batch_size):
            batch = rows[start : start + batch_size]
            predicted = model(
                molecule[compound_index[batch]], protein[target_index[batch]]
            )
            total += float(((predicted - y[batch]) ** 2).sum())
    return float(np.sqrt(total / len(rows)))


def train_head(
    *,
    molecule: torch.Tensor,
    protein: torch.Tensor,
    compound_index: torch.Tensor,
    target_index: torch.Tensor,
    y: torch.Tensor,
    fit_rows: np.ndarray,
    stop_rows: np.ndarray,
    hidden_sizes: list[int],
    dropout: float,
    lr: float,
    weight_decay: float,
    epochs: int,
    patience: int,
    batch_size: int,
    seed: int,
    device: torch.device,
) -> TrainResult:
    """Fit the head, stopping when the held-out inner RMSE stops improving.

    The best state is kept and restored at the end rather than returning the
    last epoch's weights: with patience 10, the returned model would otherwise
    be ten epochs past its own best.
    """
    torch.manual_seed(seed)
    model = FusionHead(
        molecule.shape[1], protein.shape[1], hidden_sizes, dropout
    ).to(device)
    optimiser = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=weight_decay)

    fit = torch.as_tensor(fit_rows, device=device, dtype=torch.long)
    stop = torch.as_tensor(stop_rows, device=device, dtype=torch.long)
    generator = torch.Generator(device="cpu").manual_seed(seed)

    best_rmse = float("inf")
    best_epoch = 0
    best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
    epochs_run = 0

    for epoch in range(1, epochs + 1):
        epochs_run = epoch
        model.train()
        order = torch.randperm(len(fit), generator=generator).to(device)
        for start in range(0, len(fit), batch_size):
            batch = fit[order[start : start + batch_size]]
            optimiser.zero_grad(set_to_none=True)
            predicted = model(
                molecule[compound_index[batch]], protein[target_index[batch]]
            )
            loss = ((predicted - y[batch]) ** 2).mean()
            loss.backward()
            optimiser.step()

        inner = _batched_rmse(
            model,
            molecule,
            protein,
            compound_index,
            target_index,
            y,
            stop,
            batch_size * 4,
        )
        if inner < best_rmse:
            best_rmse, best_epoch = inner, epoch
            best_state = {
                k: v.detach().clone() for k, v in model.state_dict().items()
            }
        elif epoch - best_epoch >= patience:
            break

    model.load_state_dict(best_state)
    return TrainResult(
        model=model,
        best_epoch=best_epoch,
        best_inner_rmse=best_rmse,
        epochs_run=epochs_run,
        n_fit=len(fit_rows),
        n_stop=len(stop_rows),
    )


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


def row_groups(
    interim: "Path", compound_index: np.ndarray, target_index: np.ndarray
) -> dict[str, np.ndarray | None]:
    """Per-row group ids for every inner grouping the config can name.

    The compound and target cluster files are the same ones the splits
    themselves were built from, so the inner split groups rows exactly the way
    the outer split did rather than by a second, almost-identical clustering.
    `temporal` is RT's first-reporting year and is absent until
    `11_rt_split.py` has run.
    """
    years = interim / "rt_row_years.npy"
    return {
        "random": None,
        "compound": np.load(interim / "compound_clusters.npy")[compound_index],
        "target": np.load(interim / "target_clusters.npy")[target_index],
        "temporal": np.load(years) if years.exists() else None,
    }


def fit_for_split(
    *,
    molecule_table: np.ndarray,
    protein_table: np.ndarray,
    compound_index: np.ndarray,
    target_index: np.ndarray,
    y: "torch.Tensor",
    compound_device: "torch.Tensor",
    target_device: "torch.Tensor",
    train_rows: np.ndarray,
    groups: np.ndarray | None,
    head: dict,
    seed: int,
    device: "torch.device",
    inner_mode: str = "grouped",
) -> tuple[TrainResult, "torch.Tensor", "torch.Tensor"]:
    """Everything one split needs: inner split, standardisers, trained head.

    Lives here rather than in `09_m1.py` because `10_diagnostics.py` has to
    reproduce the same fitted model bit for bit before it can lie to it about
    one side of each pair. Two copies of this orchestration would drift, and
    the drift would show up as a diagnostic about a model that was never
    scored.

    Returns the standardised tables alongside the model, because predicting
    needs them and they are specific to this split's statistics.
    """
    fit_rows, stop_rows = inner_split(
        train_rows, groups, head["inner_val_fraction"], seed, mode=inner_mode
    )

    # Fitted on the fitting rows only, not on all of training: the standardiser
    # is part of the model, so letting it see the early-stopping rows would
    # bias the epoch it chooses.
    molecule = torch.as_tensor(
        Standardiser.fit(molecule_table, compound_index[fit_rows]).apply(
            molecule_table
        ),
        device=device,
    )
    protein = torch.as_tensor(
        Standardiser.fit(protein_table, target_index[fit_rows]).apply(protein_table),
        device=device,
    )

    result = train_head(
        molecule=molecule,
        protein=protein,
        compound_index=compound_device,
        target_index=target_device,
        y=y,
        fit_rows=fit_rows,
        stop_rows=stop_rows,
        hidden_sizes=list(head["hidden_sizes"]),
        dropout=head["dropout"],
        lr=head["lr"],
        weight_decay=head["weight_decay"],
        epochs=head["epochs"],
        patience=head["early_stopping_patience"],
        batch_size=head["batch_size_train"],
        seed=seed,
        device=device,
    )
    return result, molecule, protein


def predict_pairs(
    model: FusionHead,
    molecule: torch.Tensor,
    protein: torch.Tensor,
    compound_rows: np.ndarray,
    target_rows: np.ndarray,
    batch_size: int,
) -> np.ndarray:
    """Predictions for explicitly paired molecule and protein table rows.

    Takes entity rows rather than dataset rows, so a caller can pair a molecule
    with a protein the dataset never paired it with. That is what the stage-8
    substitution tests do, and routing them through the same forward pass as
    the real predictions is the point -- a separate code path for the swapped
    rows could differ from the one being diagnosed.
    """
    if len(compound_rows) != len(target_rows):
        raise ValueError("compound and target row arrays must be the same length")
    device = molecule.device
    compounds = torch.as_tensor(compound_rows, device=device, dtype=torch.long)
    targets = torch.as_tensor(target_rows, device=device, dtype=torch.long)
    model.eval()
    out = np.empty(len(compound_rows), dtype=np.float64)
    with torch.no_grad():
        for start in range(0, len(compounds), batch_size):
            stop = start + batch_size
            predicted = model(
                molecule[compounds[start:stop]], protein[targets[start:stop]]
            )
            out[start : start + len(predicted)] = predicted.double().cpu().numpy()
    return out


def predict(
    model: FusionHead,
    molecule: torch.Tensor,
    protein: torch.Tensor,
    compound_index: torch.Tensor,
    target_index: torch.Tensor,
    rows: np.ndarray,
    batch_size: int,
) -> np.ndarray:
    """Predictions for the given dataset rows, in the order given."""
    index = torch.as_tensor(rows, device=molecule.device, dtype=torch.long)
    return predict_pairs(
        model,
        molecule,
        protein,
        compound_index[index].cpu().numpy(),
        target_index[index].cpu().numpy(),
        batch_size,
    )
