"""View A's engine: one molecule in, a ranked target profile with its four
confidence signals out.

The served model is M0 (K69), so everything here runs on CPU from the bundle
`dti.artifacts` loads: fingerprint bits for the query, the stored protein
features for the 565 targets in scope, one LightGBM call, then the signals.
Nothing imports torch, which is the point of K69 -- `dti.similarity` does, so
the Tanimoto here is computed against the bundle's own bit matrix instead.

**The two ranking axes are both returned and neither is called the score.**
Mean pChEMBL differs between families by 0.72 log units, so a raw prediction
of 7.1 on a kinase and 7.1 on an ion channel do not mean the same thing. The
raw value and the value standardised against that target's own training
distribution go back side by side; the interface sorts by either and the user
sees which column produced the order.

**The four signals are not reduced to a badge.** Chemical novelty describes
the molecule, target reliability describes the target, the interval describes
the pair, and the evidence panel describes neither -- it is measured data.
Collapsing them into one number would hide which one is broken, which is the
one thing the user needs to know.

**What the engine refuses to say.** No row here is a claim that a pair does
not interact: a low prediction is a low prediction, and ChEMBL holds no
reliable negatives. The claim-limit sentence (K27) ships with every response
from `dti.artifacts.CLAIM_LIMIT`.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Callable

import numpy as np
import pandas as pd

from dti.artifacts import Bundle
from dti.conformal import GREY, INSUFFICIENT, RELIABLE
from dti.retrieval import novelty_bucket

# A molecule the fingerprinter cannot read. Raised rather than returning an
# all-zero fingerprint: zero bits would sail through the model and come back
# as a confident profile for a molecule that was never parsed.
class UnreadableMolecule(ValueError):
    """The query SMILES could not be parsed."""


@dataclass(frozen=True)
class Analogue:
    """One measured neighbour for the evidence panel (signal 4)."""

    chembl_id: str
    canonical_smiles: str
    similarity: float
    measured_pchembl: float
    action_type: str | None

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class TargetRow:
    """One row of the target profile, with every signal that belongs to it."""

    tid: int
    target_chembl_id: str
    pref_name: str
    family: str

    prediction: float
    standardised: float | None

    interval_low: float | None
    interval_high: float | None
    interval_certified: bool

    novelty: float
    novelty_bucket: str

    reliability_flag: str
    reliability_beat_rate: float | None
    reliability_n: int

    known_pair: bool
    known_action_type: str | None
    known_pchembl: float | None

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


def tanimoto_to_set(query_bits: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Tanimoto from one fingerprint to every row of a bit matrix.

    Written here rather than taken from `dti.similarity`, whose GPU path
    imports torch, and rather than `dti.molecules.tanimoto_matrix`, which
    builds an n x m float matrix -- for a single query against 190,339
    molecules that is a 1.5 GB allocation for 190,339 numbers.
    """
    query = np.asarray(query_bits, dtype=np.float32).ravel()
    reference = np.asarray(matrix, dtype=np.uint8)
    intersection = reference @ query
    union = reference.sum(axis=1) + query.sum() - intersection
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(union > 0, intersection / union, 0.0)
    return np.asarray(out, dtype=np.float64)


def fingerprint_query(
    smiles: str,
    *,
    n_bits: int,
    fingerprinter: Callable[[str], np.ndarray] | None = None,
) -> np.ndarray:
    """Bit vector for the query molecule, as uint8 of length `n_bits`.

    `fingerprinter` is injected so the service's own tests can run without
    RDKit; the default is the same ECFP4 generator the dataset was built
    with, because a query featurised differently from the training rows would
    be scored against features that mean something else.
    """
    if fingerprinter is None:
        from dti.molecules import fingerprint_matrix, make_fingerprint_generator

        generator = make_fingerprint_generator(n_bits=n_bits)
        bits = fingerprint_matrix([smiles], generator)[0]
    else:
        bits = np.asarray(fingerprinter(smiles), dtype=np.uint8).ravel()

    if bits.size != n_bits:
        raise UnreadableMolecule(
            f"fingerprint has {bits.size} bits, the bundle was built with {n_bits}"
        )
    if not bits.any():
        raise UnreadableMolecule(f"RDKit could not read the molecule {smiles!r}")
    return bits.astype(np.uint8)


def _assemble(query_bits: np.ndarray, protein_features) -> Any:
    """One row per target: the query's bits beside each target's features."""
    from scipy import sparse

    n_targets = protein_features.shape[0]
    molecule = sparse.csr_matrix(
        np.broadcast_to(query_bits, (n_targets, query_bits.size))
    )
    return sparse.hstack([molecule, protein_features], format="csr")


def _reliability_lookup(reliability: pd.DataFrame) -> dict[int, dict[str, Any]]:
    out: dict[int, dict[str, Any]] = {}
    for row in reliability.to_dict("records"):
        out[int(row["tid"])] = row
    return out


def _known_pairs(bundle: Bundle, smiles: str) -> dict[int, dict[str, Any]]:
    """The query's own measured targets, keyed by tid.

    Matched on canonical SMILES, which is what the dataset deduplicates on,
    so this finds the molecule itself and not a near neighbour. A hit means
    "ChEMBL has a measurement for this pair"; the model's prediction for that
    row is still shown, because the interface marks known pairs rather than
    hiding them -- the user judges the engine by how it ranks what is known.
    """
    measured = bundle.measurements
    hits = measured[measured["canonical_smiles"] == smiles]
    out: dict[int, dict[str, Any]] = {}
    for row in hits.to_dict("records"):
        out[int(row["tid"])] = row
    return out


def predict_targets(
    bundle: Bundle,
    smiles: str,
    *,
    fingerprinter: Callable[[str], np.ndarray] | None = None,
    query_bits: np.ndarray | None = None,
) -> tuple[list[TargetRow], dict[str, Any]]:
    """Score one molecule against every target in scope.

    Returns the rows and a small summary: the molecule's novelty, its bucket,
    whether that bucket has a certified interval, and the number of its
    already-measured targets. The caller sorts; this returns the profile in
    the bundle's target order so that two calls are comparable row by row.
    """
    n_bits = int(bundle.fingerprints.shape[1])
    if query_bits is None:
        query_bits = fingerprint_query(
            smiles, n_bits=n_bits, fingerprinter=fingerprinter
        )
    else:
        query_bits = np.asarray(query_bits, dtype=np.uint8).ravel()

    novelty = float(tanimoto_to_set(query_bits, bundle.fingerprints).max(initial=0.0))
    bucket = novelty_bucket(novelty, bundle.novelty_edges)
    radius = bundle.radius_for(bucket)
    certified = bool(np.isfinite(radius))

    predictions = np.asarray(
        bundle.model.predict(_assemble(query_bits, bundle.protein_features)),
        dtype=np.float64,
    )
    if predictions.size != bundle.n_targets:
        raise RuntimeError(
            f"the model returned {predictions.size} predictions for "
            f"{bundle.n_targets} targets"
        )

    reliability = _reliability_lookup(bundle.reliability)
    known = _known_pairs(bundle, smiles)

    rows: list[TargetRow] = []
    for position, target in enumerate(bundle.targets.to_dict("records")):
        tid = int(target["tid"])
        prediction = float(predictions[position])

        sd = float(target.get("train_sd") or 0.0)
        mean = target.get("train_mean")
        standardised = (
            float((prediction - float(mean)) / sd)
            if sd > 0 and mean is not None and np.isfinite(float(mean))
            else None
        )

        flag = reliability.get(tid)
        hit = known.get(tid)
        rows.append(
            TargetRow(
                tid=tid,
                target_chembl_id=str(target.get("target_chembl_id", "")),
                pref_name=str(target.get("pref_name", "")),
                family=str(target.get("family", "")),
                prediction=prediction,
                standardised=standardised,
                interval_low=prediction - radius if certified else None,
                interval_high=prediction + radius if certified else None,
                interval_certified=certified,
                novelty=novelty,
                novelty_bucket=bucket,
                reliability_flag=str(flag["flag"]) if flag else INSUFFICIENT,
                reliability_beat_rate=(
                    float(flag["beat_rate"])
                    if flag is not None and np.isfinite(float(flag["beat_rate"]))
                    else None
                ),
                reliability_n=int(flag["n_out_of_fold"]) if flag else 0,
                known_pair=hit is not None,
                known_action_type=(
                    str(hit["action_type"])
                    if hit is not None and hit.get("action_type")
                    else None
                ),
                known_pchembl=float(hit["pchembl_value"]) if hit is not None else None,
            )
        )

    summary = {
        "smiles": smiles,
        "novelty": novelty,
        "novelty_bucket": bucket,
        "interval_certified": certified,
        "interval_radius": radius if certified else None,
        "level": bundle.level,
        "n_targets": bundle.n_targets,
        "n_known_targets": len(known),
        "reliable_targets": sum(1 for r in rows if r.reliability_flag == RELIABLE),
        "grey_targets": sum(1 for r in rows if r.reliability_flag == GREY),
    }
    return rows, summary


def rank(rows: list[TargetRow], by: str, limit: int | None = None) -> list[TargetRow]:
    """Order a profile by one of the two axes, missing values last.

    `target_standardised` is the bundle's default because raw pChEMBL is not
    comparable between targets; a target with no training spread has no
    standardised value and sinks rather than being given a zero, which would
    put it in the middle of the order as though it had been measured there.
    """
    if by == "raw_prediction":
        key = lambda row: (0, -row.prediction)  # noqa: E731
    elif by == "target_standardised":
        key = lambda row: (  # noqa: E731
            1 if row.standardised is None else 0,
            -(row.standardised if row.standardised is not None else 0.0),
        )
    else:
        raise ValueError(
            f"unknown ranking axis {by!r}; the bundle names "
            "'raw_prediction' and 'target_standardised'"
        )
    ordered = sorted(rows, key=key)
    return ordered[:limit] if limit else ordered


def evidence_for(
    bundle: Bundle,
    tid: int,
    query_bits: np.ndarray,
    *,
    limit: int | None = None,
) -> list[Analogue]:
    """Signal 4: the nearest MEASURED molecules for one target.

    Measured rows only, with their real pChEMBL values. This panel is what
    keeps the product standing if the model is weak -- a retrieval tool over
    curated measurements -- so a predicted value never enters it.
    """
    limit = limit or int(bundle.manifest["evidence_neighbours"])
    measured = bundle.measurements
    rows = measured[measured["tid"] == int(tid)]
    if rows.empty:
        return []

    positions = rows["compound_position"].to_numpy(dtype=np.int64)
    similarity = tanimoto_to_set(query_bits, bundle.fingerprints[positions])
    order = np.argsort(-similarity)[:limit]

    records = rows.to_dict("records")
    out: list[Analogue] = []
    for index in order:
        record = records[int(index)]
        out.append(
            Analogue(
                chembl_id=str(record.get("molecule_chembl_id", "")),
                canonical_smiles=str(record["canonical_smiles"]),
                similarity=float(similarity[int(index)]),
                measured_pchembl=float(record["pchembl_value"]),
                action_type=(
                    str(record["action_type"]) if record.get("action_type") else None
                ),
            )
        )
    return out
