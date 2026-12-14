"""Stage 9: export everything the service serves, and nothing else.

    .venv/Scripts/python.exe -I scripts/14_export_service_artifacts.py
    .venv/Scripts/python.exe -I scripts/14_export_service_artifacts.py --dry-run

K69 fixes the served model as M0, so this writes one LightGBM regressor and the
tables the four confidence signals need. The service never imports torch: M1's
embeddings stay in the measurement layer, and the 65 MB of distributed assets
the design budgets for are the tables below, not model weights.

**The fit here is the whole dataset (K71).** Holding out "the test fold" is
not available: each of the 13 regimes draws its own, and across the 75 split
files their union is 100% of the dataset -- a row that is train in R1 is test
in R4a_gpcr. The 9th-stage plan asked for train + val only; that set is empty,
so K71 records the measurement and keeps the product's fit whole. The manifest
says `fit: "all_rows"`, so nobody can read a service prediction as an
out-of-fold one, and K71 states the cost: this fit's own accuracy is measured
nowhere.

**The signals are not recomputed here.** Signal 2 comes from
`target_reliability.parquet` and the interval radii from
`confidence_runs.parquet`, both written by `13_confidence.py` from out-of-fold
validation rows. Recomputing either from this all-rows fit would make both
signals optimistic exactly where they are supposed to warn, which is design
rule 4 for signal 2 and the whole point of calibration for signal 3.

**Effect direction is read from ChEMBL or left empty.** The model predicts no
direction (K27 and the design's own table), so `action_type` is shown for
KNOWN pairs only. It is not in `dataset.parquet`, so it is pulled from the
ChEMBL dump when that is on disk; without the dump the column ships empty and
the manifest says so, rather than the interface quietly losing a panel.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.artifacts import save_bundle  # noqa: E402
from dti.classical import build_design_matrix, fit_gbm  # noqa: E402
from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.conformal import INSUFFICIENT  # noqa: E402

# The direction field, for known pairs only. Keyed on ChEMBL ids rather than
# on the internal tid/position so that a re-extraction with different row
# order cannot misalign it.
MECHANISM_SQL = """
SELECT md.chembl_id AS compound_chembl_id,
       td.chembl_id AS target_chembl_id,
       dm.action_type AS action_type
FROM drug_mechanism dm
JOIN molecule_dictionary md ON md.molregno = dm.molregno
JOIN target_dictionary  td ON td.tid      = dm.tid
WHERE dm.action_type IS NOT NULL
"""


def target_table(data: pd.DataFrame, design) -> pd.DataFrame:
    """One row per target, in the row order of the protein feature matrix.

    `train_mean` and `train_sd` are that target's own pChEMBL distribution over
    the whole dataset: the second ranking axis standardises against them, and a
    target measured on a handful of compounds gets a small `n` here so the
    interface can say so rather than showing a confident z-score.
    """
    targets = data.drop_duplicates("tid").sort_values("tid").reset_index(drop=True)
    stats = data.groupby("tid")["pchembl"].agg(["mean", "std", "size"])

    frame = pd.DataFrame(
        {
            "tid": targets["tid"].astype(np.int64),
            "target_chembl_id": targets["target_chembl_id"].astype(str),
            "pref_name": targets["domain_name"].astype(str),
            "accession": targets["accession"].astype(str),
            "family": targets["family"].astype(str),
        }
    )
    frame["train_mean"] = frame["tid"].map(stats["mean"]).astype(np.float64)
    frame["train_sd"] = frame["tid"].map(stats["std"]).astype(np.float64)
    frame["n_train"] = frame["tid"].map(stats["size"]).astype(np.int64)

    # The invariant the bundle depends on: `protein_features` was built from
    # `data.drop_duplicates("tid").sort_values("tid")`, so this table is in
    # that order and position i of one is target i of the other.
    if len(frame) != design.protein.shape[0]:
        raise SystemExit(
            f"{len(frame)} targets but {design.protein.shape[0]} protein rows; "
            "build_design_matrix and this table disagree"
        )
    return frame


def measurement_table(
    data: pd.DataFrame, design, mechanisms: pd.DataFrame | None
) -> pd.DataFrame:
    """The evidence panel's data: measured pairs, with their real values.

    `compound_position` is the row of `fingerprints.npy`, so the panel can take
    a Tanimoto against the query without re-fingerprinting anything.
    """
    frame = pd.DataFrame(
        {
            "tid": data["tid"].astype(np.int64),
            "target_chembl_id": data["target_chembl_id"].astype(str),
            "molecule_chembl_id": data["compound_chembl_id"].astype(str),
            "canonical_smiles": data["canonical_smiles"].astype(str),
            "compound_position": design.compound_index.astype(np.int64),
            "pchembl_value": data["pchembl"].astype(np.float64),
            "n_measurements": data["n_measurements"].astype(np.int64),
            "max_phase": data["max_phase"],
            # Carried through so the interface can mark a pair whose own
            # measurements disagree by more than the dataset's threshold --
            # the flag exists in the dataset and hiding it here would make the
            # panel look more certain than the data behind it.
            "inconsistent": data["inconsistent"].astype(bool),
        }
    )

    if mechanisms is None or mechanisms.empty:
        frame["action_type"] = pd.Series([None] * len(frame), dtype="object")
        return frame

    return frame.merge(
        mechanisms.drop_duplicates(["compound_chembl_id", "target_chembl_id"]),
        left_on=["molecule_chembl_id", "target_chembl_id"],
        right_on=["compound_chembl_id", "target_chembl_id"],
        how="left",
    ).drop(columns=["compound_chembl_id"])


def reliability_table(config, targets: pd.DataFrame) -> pd.DataFrame:
    """Signal 2, read from the out-of-fold run and keyed back to tids.

    `13_confidence.py` records the flag against the target's POSITION in the
    design matrix, not its tid. The positions come from the same
    `sort_values("tid")` order as `targets`, so position i is `targets.tid[i]`
    -- mapped here rather than in the API, where a wrong join would attach a
    reassuring flag to the wrong protein.
    """
    path = config.path("interim") / "target_reliability.parquet"
    if not path.exists():
        raise SystemExit(
            f"{path} missing; run scripts/13_confidence.py before exporting -- "
            "signal 2 has to be out of fold and cannot be computed here"
        )

    settings = config["service"]
    frame = pd.read_parquet(path)
    frame = frame[frame["model"] == "M0"]
    if frame.empty:
        raise SystemExit(
            f"{path} holds no M0 rows; the served model is M0 (K69) and its "
            "flag may not be taken from another model's run"
        )

    # One flag per target: the mean beat rate over seeds, and the flag that the
    # majority of seeds gave. Seeds disagreeing on the flag is itself worth
    # seeing, so the count is kept rather than smoothed away.
    grouped = frame.groupby("target")
    rows = []
    for position, group in grouped:
        flags = group["flag"].value_counts()
        rows.append(
            {
                "position": int(position),
                "n_out_of_fold": int(group["n_out_of_fold"].mean().round()),
                "beat_rate": float(group["beat_rate"].mean()),
                "lower": float(group["lower"].mean()),
                "upper": float(group["upper"].mean()),
                "flag": str(flags.index[0]),
                "n_seeds": int(len(group)),
                "seeds_agree": bool(len(flags) == 1),
            }
        )

    out = pd.DataFrame(rows)
    positions = targets.index.to_numpy()
    out = out[out["position"].isin(positions)]
    out["tid"] = targets.loc[out["position"], "tid"].to_numpy()

    # A target the flag's regime never evaluated is not silently reliable: it
    # gets the "evaluation insufficient" flag, which is a different message
    # from the grey one and sends the user somewhere else (design rule 3).
    missing = targets.loc[~targets.index.isin(out["position"]), "tid"]
    if len(missing):
        out = pd.concat(
            [
                out,
                pd.DataFrame(
                    {
                        "position": -1,
                        "tid": missing.to_numpy(),
                        "n_out_of_fold": 0,
                        "beat_rate": np.nan,
                        "lower": np.nan,
                        "upper": np.nan,
                        "flag": INSUFFICIENT,
                        "n_seeds": 0,
                        "seeds_agree": True,
                    }
                ),
            ],
            ignore_index=True,
        )
    print(
        f"  signal 2: {int((out['flag'] != INSUFFICIENT).sum())} of "
        f"{len(out)} targets carry a measured flag "
        f"(regime {settings['calibration_regime']!r} is the interval's, the "
        "flag's own regime is fixed in `confidence:`)"
    )
    return out.drop(columns=["position"]).sort_values("tid").reset_index(drop=True)


def calibration_block(config) -> dict:
    """Signal 3: the radius per novelty bucket, at the served model's seed.

    Taken from the measured run rather than recomputed, and from one seed
    rather than averaged, because seed spread measures model variance and the
    interval measures prediction error -- `confidence:` forbids merging them.
    The other seeds' radii ride along as context.
    """
    path = config.path("interim") / "confidence_runs.parquet"
    if not path.exists():
        raise SystemExit(
            f"{path} missing; run scripts/13_confidence.py before exporting"
        )

    settings = config["service"]
    regime = settings["calibration_regime"]
    variant = settings["calibration_variant"]
    seed = int(settings["fit_seed"])

    frame = pd.read_parquet(path)
    chosen = frame[
        (frame["model"] == "M0")
        & (frame["regime"] == regime)
        & (frame["variant"] == variant)
    ]
    if chosen.empty:
        raise SystemExit(
            f"{path} has no M0 rows for regime {regime!r} variant {variant!r}; "
            "run 13_confidence.py for that regime or change `service:`"
        )

    served = chosen[chosen["seed"] == seed]
    if served.empty:
        raise SystemExit(
            f"{path} has no seed {seed} for regime {regime!r}; the served model "
            "is fitted at that seed and its interval must come from it"
        )

    per_bucket = {}
    for row in served.to_dict("records"):
        radius = float(row["radius"])
        per_bucket[str(row["bucket"])] = {
            # inf is how `dti.conformal` spells an uncertified bucket; JSON has
            # no inf, so it travels as null and `Bundle.radius_for` turns it
            # back into inf. The interface prints "kalibre edilemedi".
            "radius": None if not np.isfinite(radius) else radius,
            "n_calibration": int(row["n_calibration"]),
            "measured_coverage": float(row["coverage"]),
            "mean_width": float(row["mean_width"]),
            "n_eval": int(row["n_eval"]),
        }

    spread = {
        str(bucket): sorted(
            float(r) for r in group["radius"] if np.isfinite(float(r))
        )
        for bucket, group in chosen.groupby("bucket")
    }
    return {
        "regime": regime,
        "variant": variant,
        "seed": seed,
        "per_bucket": per_bucket,
        "seed_spread": spread,
        "seed_spread_is_not_merged": True,
    }


def mechanism_table(config) -> pd.DataFrame | None:
    """`action_type` for known pairs, when the ChEMBL dump is on disk."""
    db = REPO_ROOT / config["paths"]["chembl_sqlite"]
    if not db.exists():
        print(
            f"  note: {db.relative_to(REPO_ROOT)} is absent, so the direction "
            "column ships empty; the manifest records it"
        )
        return None

    from dti.chembl import connect

    with connect(db) as conn:
        return pd.read_sql_query(MECHANISM_SQL, conn)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="build every table and check it, then write nothing",
    )
    args = parser.parse_args()

    config = load_config()
    out_dir = config.path("service")
    seed = int(config["service"]["fit_seed"])

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    y = data["pchembl"].to_numpy(np.float64)

    print("Building the design matrix")
    started = time.perf_counter()
    design = build_design_matrix(config, data)
    print(
        f"  {design.X.shape[0]:,} x {design.X.shape[1]:,}  "
        f"{time.perf_counter() - started:.0f}s"
    )

    targets = target_table(data, design)
    mechanisms = mechanism_table(config)
    measurements = measurement_table(data, design, mechanisms)
    reliability = reliability_table(config, targets)
    calibration = calibration_block(config)

    print(f"Fitting the served M0 on all {design.X.shape[0]:,} rows, seed {seed}")
    started = time.perf_counter()
    model = fit_gbm(
        design.X, y, dict(config["models"]["m0_classical"]["params"]), seed=seed
    )
    print(f"  {time.perf_counter() - started:.0f}s")

    if args.dry_run:
        print("\nDry run: nothing written. Tables that would ship:")
        for name, frame in (
            ("targets", targets),
            ("measurements", measurements),
            ("reliability", reliability),
        ):
            print(f"  {name:<14} {len(frame):>9,} rows  {len(frame.columns)} columns")
        print(f"  calibration    {len(calibration['per_bucket'])} buckets")
        return 0

    manifest = save_bundle(
        out_dir,
        config=config,
        model=model,
        targets=targets,
        protein_features=design.protein,
        fingerprints=design.fingerprints,
        measurements=measurements,
        reliability=reliability,
        calibration=calibration,
        extra={
            "fit": "all_rows",
            "fit_note": (
                "Ürünün fit'i: bütün satırlar. Tezdeki ölçümler 13 rejimden "
                "gelir; bu fit kat dışı değildir ve öyle okunamaz."
            ),
            "calibration_regime": calibration["regime"],
            "direction_source": (
                "chembl_drug_mechanism" if mechanisms is not None else "absent"
            ),
            "chembl_version": config.get("data_sources", {}).get("chembl_version"),
        },
    )

    total = sum(p.stat().st_size for p in out_dir.iterdir() if p.is_file())
    print(f"\nBundle -> {out_dir.relative_to(REPO_ROOT)}  ({total / 1e6:.0f} MB)")
    for key in ("model", "fit_seed", "n_targets", "n_measurements", "licence"):
        print(f"  {key:<16} {manifest[key]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
