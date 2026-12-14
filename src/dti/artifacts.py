"""The served bundle: what stage 9 ships and how it is read back.

K69 fixes the served model as M0, so this bundle carries a LightGBM regressor
and the tables the four confidence signals need -- and no transformer weights.
The service never imports torch; `scripts/14_export_service_artifacts.py`
writes what is here and `api/main.py` reads it.

**The bundle is a contract, not a directory of files.** Every reader goes
through `load_bundle`, which refuses a bundle whose manifest does not match
`BUNDLE_VERSION` rather than reading an older layout and serving different
columns under the same names. A served interval that came from a stale
calibration table is the failure this guards against: it would look exactly
like a good one. The layout is one half of the contract; the other is the
joblib that wrote `m0.joblib`, which the manifest records and `load_bundle`
refuses to read across a `major.minor` gap (K73).

**Fingerprints travel packed.** They are bit vectors, and storing one bit per
byte cost 390 MB of a 402 MB bundle -- six times the 65 MB the design budgets
for distributed assets. `save_bundle` calls `np.packbits` and `load_bundle`
unpacks, so `Bundle.fingerprints` is the same 0/1 `uint8` matrix every caller
already expects and only the file on disk changed (bundle version 2).

**Derived ChEMBL data travels with its licence.** The measurement table, the
neighbour index and the reliability table are derived from ChEMBL, which is
CC BY-SA 3.0, so the attribution and the share-alike notice live in the
manifest and go wherever the bundle goes. A bundle without them does not load.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

BUNDLE_VERSION = 3

MANIFEST = "manifest.json"
MODEL = "m0.joblib"
TARGETS = "targets.parquet"
PROTEIN_FEATURES = "protein_features.npz"
FINGERPRINTS = "fingerprints.npy"
MEASUREMENTS = "measurements.parquet"
RELIABILITY = "reliability.parquet"
CALIBRATION = "calibration.json"
# Optional, and deliberately not in REQUIRED_FILES: a bundle without the
# disease layer still serves every prediction it could before. Whether a
# bundle has one is answered by the manifest, not by probing for the file.
DISEASES = "diseases.parquet"

# Every file a bundle must hold. Listed rather than globbed: a missing table
# should fail at load with its own name, not at the first request that needs
# a column it cannot find.
REQUIRED_FILES = (
    MANIFEST,
    MODEL,
    TARGETS,
    PROTEIN_FEATURES,
    FINGERPRINTS,
    MEASUREMENTS,
    RELIABILITY,
    CALIBRATION,
)

# ChEMBL's licence, carried in the manifest. The wording is the project's,
# the obligation is the licence's: attribution plus share-alike on any
# further redistribution of the derived tables.
CHEMBL_LICENCE = "CC BY-SA 3.0"
ATTRIBUTION = (
    "Türetilmiş veriler ChEMBL (EMBL-EBI) kaynaklıdır, CC BY-SA 3.0 ile "
    "lisanslıdır; yeniden dağıtımda aynı lisans ve atıf şartı geçerlidir."
)

# K27, served with every response that carries a prediction. Not a footer and
# not optional: the claim level is the product's main risk, so the sentence
# ships inside the bundle and the API cannot answer without it.
CLAIM_LIMIT = (
    "Bir ilacın bilinen hedefini geri bulmak, o ilacın yeni bir hastalıkta "
    "işe yarayacağını göstermez. Çıktı birimi, yönü bilinmeyen bir bağlanma "
    "hipotezidir."
)


class BundleError(RuntimeError):
    """A bundle that cannot be served, with the reason in the message."""


@dataclass(frozen=True)
class Bundle:
    """Everything one request needs, loaded once at start-up.

    `targets` is ordered by the row order of `protein_features`: the two are
    indexed together when a request assembles its rows, and a reorder of one
    without the other would silently score every compound against the wrong
    proteins. `load_bundle` checks the lengths agree; nothing downstream
    re-checks, so the invariant lives here.
    """

    directory: Path
    manifest: dict[str, Any]
    model: Any
    targets: pd.DataFrame
    protein_features: Any
    fingerprints: np.ndarray
    measurements: pd.DataFrame
    reliability: pd.DataFrame
    calibration: dict[str, Any]
    # None when this bundle was exported without the disease layer. Every
    # reader has to handle that: the layer needs a network pull that the
    # measurement pipeline does not, so its absence is ordinary, not broken.
    diseases: pd.DataFrame | None = None

    @property
    def has_disease_layer(self) -> bool:
        return self.diseases is not None

    @property
    def n_targets(self) -> int:
        return len(self.targets)

    @property
    def novelty_edges(self) -> tuple[float, float]:
        low, high = self.manifest["novelty_bucket_edges"]
        return float(low), float(high)

    @property
    def level(self) -> float:
        return float(self.manifest["level"])

    def radius_for(self, bucket: str) -> float:
        """The conformal radius for a novelty bucket, or inf when uncertified.

        Design rule 2: a bucket below the calibration floor gets no interval.
        `inf` is how `dti.conformal` already spells that, so the caller tests
        `isfinite` exactly as the measurement layer does and the interface
        prints "kalibre edilemedi" instead of a number.
        """
        entry = self.calibration["per_bucket"].get(bucket)
        if entry is None:
            return float("inf")
        radius = entry["radius"]
        return float("inf") if radius is None else float(radius)


def _series(version: str) -> str:
    """`major.minor` of a version string: what a joblib dump has to match.

    Patch releases do not change the dump format, so pinning the whole string
    would reject bundles that read back perfectly. K73 draws the line here.
    """
    parts = str(version).split(".")
    return ".".join(parts[:2]) if len(parts) >= 2 else str(version)


def _manifest_for(
    config,
    *,
    n_targets: int,
    n_molecules: int,
    n_measurements: int,
    joblib_version: str,
    fingerprint_bits: int,
    disease_layer: dict[str, Any] | None = None,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    confidence = config["confidence"]
    service = config["service"]
    manifest = {
        "bundle_version": BUNDLE_VERSION,
        "model": "M0",
        "model_reason": "K69",
        # The writing joblib's version. `bundle_version` covers the layout;
        # this covers the one file the layout cannot describe, m0.joblib
        # itself (K73).
        "joblib_version": str(joblib_version),
        # Fingerprints are stored packed, 8 bits to the byte. The width cannot
        # be read back off the packed array, so it is recorded here and
        # `load_bundle` unpacks to exactly this many columns.
        "fingerprint_bits": int(fingerprint_bits),
        "fit_seed": int(service["fit_seed"]),
        "level": float(confidence["level"]),
        "novelty_bucket_edges": list(confidence["novelty_bucket_edges"]),
        "evidence_neighbours": int(service["evidence_neighbours"]),
        "ranking_axes": list(service["ranking_axes"]),
        "default_sort": service["default_sort"],
        "n_targets": int(n_targets),
        "n_molecules": int(n_molecules),
        "n_measurements": int(n_measurements),
        "licence": CHEMBL_LICENCE,
        "attribution": ATTRIBUTION,
        "claim_limit": CLAIM_LIMIT,
        # The disease layer's provenance, or None when the bundle has none.
        # Open Targets recomputes its association scores every release, so a
        # score without its release is a number nobody can reproduce (K75).
        "disease_layer": disease_layer,
    }
    manifest.update(extra or {})
    return manifest


def save_bundle(
    directory: Path,
    *,
    config,
    model,
    targets: pd.DataFrame,
    protein_features,
    fingerprints: np.ndarray,
    measurements: pd.DataFrame,
    reliability: pd.DataFrame,
    calibration: dict[str, Any],
    diseases: pd.DataFrame | None = None,
    disease_layer: dict[str, Any] | None = None,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Write a bundle and return the manifest that went with it."""
    import joblib
    from scipy import sparse

    if protein_features.shape[0] != len(targets):
        raise BundleError(
            f"protein_features has {protein_features.shape[0]} rows but "
            f"targets has {len(targets)}; they are indexed together"
        )

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)

    manifest = _manifest_for(
        config,
        n_targets=len(targets),
        n_molecules=len(fingerprints),
        n_measurements=len(measurements),
        joblib_version=joblib.__version__,
        fingerprint_bits=int(np.asarray(fingerprints).shape[1]),
        disease_layer=disease_layer,
        extra=extra,
    )
    if (diseases is None) != (disease_layer is None):
        raise BundleError(
            "the disease table and its provenance travel together: a table "
            "whose Open Targets release is unknown cannot be served, and a "
            "release recorded for a table that is not there would be a lie"
        )

    joblib.dump(model, directory / MODEL)
    targets.to_parquet(directory / TARGETS, index=False)
    sparse.save_npz(directory / PROTEIN_FEATURES, sparse.csr_matrix(protein_features))
    # 8 bits to the byte: 190,339 x 2048 goes from 390 MB to 49 MB, which is
    # the difference between a bundle that fits the design's 65 MB budget and
    # one that is six times over it.
    np.save(directory / FINGERPRINTS, np.packbits(np.asarray(fingerprints), axis=1))
    measurements.to_parquet(directory / MEASUREMENTS, index=False)
    reliability.to_parquet(directory / RELIABILITY, index=False)
    (directory / CALIBRATION).write_text(
        json.dumps(calibration, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    if diseases is not None:
        diseases.to_parquet(directory / DISEASES, index=False)
    (directory / MANIFEST).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return manifest


def _unpack_fingerprints(directory: Path, manifest: dict[str, Any]) -> np.ndarray:
    """Read the packed bit matrix back as the 0/1 `uint8` callers expect.

    `np.unpackbits` cannot know the original width -- 2048 bits and 2050 bits
    both come back as 256 bytes a row -- so the manifest carries it and the
    count is passed explicitly rather than inferred.
    """
    packed = np.load(directory / FINGERPRINTS)
    bits = manifest.get("fingerprint_bits")
    if not bits:
        raise BundleError(
            f"service bundle at {directory} does not say how wide its "
            f"fingerprints are; re-export it"
        )
    return np.unpackbits(packed, axis=1, count=int(bits))


def load_bundle(directory: Path) -> Bundle:
    """Read a bundle, refusing anything the service cannot honestly serve."""
    import joblib
    from scipy import sparse

    directory = Path(directory)
    if not directory.is_dir():
        raise BundleError(
            f"no service bundle at {directory}; run "
            "scripts/14_export_service_artifacts.py"
        )

    missing = [name for name in REQUIRED_FILES if not (directory / name).is_file()]
    if missing:
        raise BundleError(
            f"service bundle at {directory} is missing {', '.join(missing)}; "
            "re-run scripts/14_export_service_artifacts.py"
        )

    manifest = json.loads((directory / MANIFEST).read_text(encoding="utf-8"))
    found = manifest.get("bundle_version")
    if found != BUNDLE_VERSION:
        raise BundleError(
            f"service bundle at {directory} is version {found!r}, this code "
            f"reads version {BUNDLE_VERSION}; re-export it"
        )
    for key in ("licence", "attribution", "claim_limit"):
        if not manifest.get(key):
            raise BundleError(
                f"service bundle at {directory} carries no {key}; the derived "
                "ChEMBL tables may not be served without it"
            )

    # m0.joblib is the one file `bundle_version` cannot describe: it is a
    # joblib dump, and a dump written under another major.minor is not
    # guaranteed to read back. Saying so by name beats an unpickling
    # traceback from inside joblib (K73).
    wrote = manifest.get("joblib_version")
    if not wrote:
        raise BundleError(
            f"service bundle at {directory} does not say which joblib wrote "
            f"{MODEL}; re-export it with this version of the exporter"
        )
    if _series(wrote) != _series(joblib.__version__):
        raise BundleError(
            f"{MODEL} at {directory} was written by joblib {wrote} and this "
            f"environment runs {joblib.__version__}; the dump format is not "
            "guaranteed across that gap. Install the pinned joblib "
            "(requirements-service.txt) or re-export the bundle here."
        )

    targets = pd.read_parquet(directory / TARGETS)
    protein_features = sparse.load_npz(directory / PROTEIN_FEATURES).tocsr()
    if protein_features.shape[0] != len(targets):
        raise BundleError(
            f"service bundle at {directory} has {protein_features.shape[0]} "
            f"protein rows for {len(targets)} targets; re-export it"
        )

    calibration = json.loads((directory / CALIBRATION).read_text(encoding="utf-8"))
    if "per_bucket" not in calibration:
        raise BundleError(
            f"calibration.json at {directory} has no per-bucket radii; "
            "re-export it"
        )

    # The manifest decides whether this bundle has a disease layer, and the
    # file has to agree with it. A declared layer whose table is missing is
    # refused by name here rather than becoming an empty panel later; an
    # undeclared table is ignored, because a score with no release behind it
    # is not something the service can stand behind (K75).
    declared = manifest.get("disease_layer")
    diseases = None
    if declared:
        path = directory / DISEASES
        if not path.is_file():
            raise BundleError(
                f"service bundle at {directory} declares an Open Targets "
                f"{declared.get('data_version', '?')} disease layer but has no "
                f"{DISEASES}; re-export it"
            )
        diseases = pd.read_parquet(path)

    return Bundle(
        directory=directory,
        manifest=manifest,
        model=joblib.load(directory / MODEL),
        targets=targets,
        protein_features=protein_features,
        fingerprints=_unpack_fingerprints(directory, manifest),
        measurements=pd.read_parquet(directory / MEASUREMENTS),
        reliability=pd.read_parquet(directory / RELIABILITY),
        calibration=calibration,
        diseases=diseases,
    )
