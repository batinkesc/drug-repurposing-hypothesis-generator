"""The stage-9 service: the bundle contract, the engine, and the API.

These run on a synthetic bundle, not on the real one. The real bundle needs
the 29 GB ChEMBL dump and an hour of fitting, so the invariants that would
otherwise only be checked by running the product are checked here instead:
that the loader refuses a bundle it cannot honestly serve, that an
uncertified novelty bucket yields no interval, that the two ranking axes are
both returned, and that the evidence panel holds measured rows only.

The bundle is deliberately tiny -- 64 fingerprint bits, three targets -- so a
real RDKit fingerprint and a real LightGBM fit both fit in a test.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.artifacts import (
    BUNDLE_VERSION,
    CALIBRATION,
    DISEASES,
    FINGERPRINTS,
    MANIFEST,
    BundleError,
    load_bundle,
    save_bundle,
)
from dti.conformal import GREY, INSUFFICIENT, RELIABLE
from dti.config import load_config
from dti.predict import (
    UnreadableMolecule,
    evidence_for,
    fingerprint_query,
    predict_targets,
    rank,
    tanimoto_to_set,
)

N_BITS = 64
N_PROTEIN = 6

# Four real, small molecules. Two of them share a scaffold so that one query
# lands in the "familiar" bucket and an unrelated one does not.
SMILES = [
    "CCO",
    "CCCO",
    "c1ccccc1",
    "c1ccc(cc1)O",
]
FAR_AWAY = "C1CC2CCC1C2"


@pytest.fixture(scope="module")
def config():
    return load_config()


def _fingerprints(smiles: list[str]) -> np.ndarray:
    from dti.molecules import fingerprint_matrix, make_fingerprint_generator

    return fingerprint_matrix(smiles, make_fingerprint_generator(n_bits=N_BITS))


def _disease_rows() -> pd.DataFrame:
    """Two targets with associations; tid 33 deliberately has none."""
    return pd.DataFrame(
        {
            "tid": [11, 11, 22],
            "approved_symbol": ["AAA1", "AAA1", "BBB2"],
            "disease_id": ["MONDO_1", "MONDO_2", "MONDO_3"],
            "disease_name": ["sahte lösemi", "sahte karsinom", "saç rengi"],
            # Out of order on purpose: the endpoint has to sort these.
            "association_score": [0.40, 0.81, 0.25],
            "therapeutic_areas": [
                ["hematologic disorder"],
                ["cancer or benign tumor"],
                ["phenotype"],
            ],
            "datasources": [["eva"], ["europepmc", "eva"], ["gwas_credible_sets"]],
            "datasource_scores": [[0.4], [0.9, 0.7], [0.25]],
            "associations_total": [1340, 1340, 900],
        }
    )


DISEASE_PROVENANCE = {
    "source": "Open Targets Platform",
    "data_version": "26.09",
    "api_version": "26.9.0",
    "pulled_on": "2026-12-14",
    "targets_covered": 2,
    "coverage_pct": 66.7,
    "rows": 3,
    "kept_per_target": 20,
    "licence": "CC0 (platform); per-source licences apply",
    "limit": "Bir ilişki skoru kanıtı sıralar.",
}


def _build(
    directory: Path,
    config,
    *,
    calibration=None,
    manifest_extra=None,
    diseases=None,
    disease_layer=None,
):
    """Write a synthetic bundle and return its directory."""
    from scipy import sparse

    rng = np.random.default_rng(0)
    fingerprints = _fingerprints(SMILES)
    protein = sparse.csr_matrix(rng.random((3, N_PROTEIN)))

    targets = pd.DataFrame(
        {
            "tid": [11, 22, 33],
            "target_chembl_id": ["CHEMBL_T1", "CHEMBL_T2", "CHEMBL_T3"],
            "pref_name": ["Kinaz alan", "GPCR alan", "Proteaz alan"],
            "accession": ["P1", "P2", "P3"],
            "family": ["kinase", "gpcr", "protease"],
            "train_mean": [6.0, 7.5, 5.0],
            # The third target has no spread, so it has no standardised value
            # and must sink in that ranking rather than scoring zero.
            "train_sd": [0.5, 1.0, 0.0],
            "n_train": [40, 30, 2],
        }
    )

    measurements = pd.DataFrame(
        {
            "tid": [11, 11, 22, 33],
            "target_chembl_id": [
                "CHEMBL_T1",
                "CHEMBL_T1",
                "CHEMBL_T2",
                "CHEMBL_T3",
            ],
            "molecule_chembl_id": ["CHEMBL_A", "CHEMBL_B", "CHEMBL_C", "CHEMBL_D"],
            "canonical_smiles": SMILES,
            "compound_position": [0, 1, 2, 3],
            "pchembl_value": [6.2, 5.8, 7.9, 5.1],
            "n_measurements": [3, 1, 2, 1],
            "max_phase": [4, 0, 4, 0],
            "inconsistent": [False, False, True, False],
            "action_type": ["INHIBITOR", None, "AGONIST", None],
        }
    )

    reliability = pd.DataFrame(
        {
            "tid": [11, 22, 33],
            "n_out_of_fold": [120, 45, 0],
            "beat_rate": [0.71, 0.42, np.nan],
            "lower": [0.62, 0.29, np.nan],
            "upper": [0.79, 0.56, np.nan],
            "flag": [RELIABLE, GREY, INSUFFICIENT],
            "n_seeds": [5, 5, 0],
            "seeds_agree": [True, False, True],
        }
    )

    # A real fit, on four rows. The numbers mean nothing; what is being tested
    # is that a joblib round-trip gives something with a working `predict`.
    import lightgbm as lgb

    X = sparse.hstack(
        [sparse.csr_matrix(fingerprints[[0, 1, 2, 3]]), protein[[0, 0, 1, 2]]],
        format="csr",
    )
    model = lgb.LGBMRegressor(n_estimators=3, min_child_samples=1, verbose=-1)
    model.fit(X, np.array([6.2, 5.8, 7.9, 5.1]))

    edges = config["confidence"]["novelty_bucket_edges"]
    default_calibration = {
        "regime": "RT",
        "variant": "per_bucket",
        "seed": 0,
        "per_bucket": {
            f"tanıdık (≥{edges[1]})": {
                "radius": 0.9,
                "n_calibration": 4000,
                "measured_coverage": 0.81,
                "mean_width": 1.8,
                "n_eval": 4000,
            },
            f"ilişkili ({edges[0]}–{edges[1]})": {
                "radius": 1.4,
                "n_calibration": 900,
                "measured_coverage": 0.78,
                "mean_width": 2.8,
                "n_eval": 900,
            },
            # Below the floor: no radius, so no interval is served.
            f"yeni (<{edges[0]})": {
                "radius": None,
                "n_calibration": 12,
                "measured_coverage": float("nan"),
                "mean_width": float("nan"),
                "n_eval": 12,
            },
        },
        "seed_spread": {},
        "seed_spread_is_not_merged": True,
    }

    save_bundle(
        directory,
        config=config,
        model=model,
        targets=targets,
        protein_features=protein,
        fingerprints=fingerprints,
        measurements=measurements,
        reliability=reliability,
        calibration=calibration or default_calibration,
        diseases=diseases,
        disease_layer=disease_layer,
        extra=manifest_extra,
    )
    return directory


@pytest.fixture(scope="module")
def bundle_dir(tmp_path_factory, config):
    return _build(tmp_path_factory.mktemp("bundle"), config)


@pytest.fixture(scope="module")
def bundle(bundle_dir):
    return load_bundle(bundle_dir)


# --------------------------------------------------------------------------
# The bundle contract
# --------------------------------------------------------------------------


def test_a_bundle_survives_a_round_trip(bundle):
    assert bundle.manifest["model"] == "M0", "K69: the served model is M0"
    assert bundle.manifest["bundle_version"] == BUNDLE_VERSION
    assert bundle.n_targets == 3
    assert bundle.fingerprints.shape == (len(SMILES), N_BITS)
    assert bundle.protein_features.shape[0] == bundle.n_targets


def test_the_loader_refuses_a_bundle_from_another_layout(tmp_path, config):
    """A version mismatch is refused, not read as if the columns still matched.

    This is the failure that would be invisible: a stale table under a
    familiar name serves numbers that look exactly like good ones.
    """
    directory = _build(tmp_path / "stale", config)
    manifest = json.loads((directory / MANIFEST).read_text(encoding="utf-8"))
    manifest["bundle_version"] = BUNDLE_VERSION + 1
    (directory / MANIFEST).write_text(
        json.dumps(manifest, ensure_ascii=False), encoding="utf-8"
    )

    with pytest.raises(BundleError, match="version"):
        load_bundle(directory)


def test_the_loader_names_the_file_that_is_missing(tmp_path, config):
    directory = _build(tmp_path / "incomplete", config)
    (directory / CALIBRATION).unlink()

    with pytest.raises(BundleError, match=CALIBRATION):
        load_bundle(directory)


def test_derived_chembl_data_may_not_be_served_without_its_licence(tmp_path, config):
    """ChEMBL is CC BY-SA 3.0 and this bundle redistributes derived tables."""
    directory = _build(tmp_path / "unlicensed", config)
    manifest = json.loads((directory / MANIFEST).read_text(encoding="utf-8"))
    manifest["attribution"] = ""
    (directory / MANIFEST).write_text(
        json.dumps(manifest, ensure_ascii=False), encoding="utf-8"
    )

    with pytest.raises(BundleError, match="attribution"):
        load_bundle(directory)


# --------------------------------------------------------------------------
# K73: m0.joblib is the one file `bundle_version` cannot describe
# --------------------------------------------------------------------------


def _rewrite_joblib_version(directory: Path, value: str | None) -> None:
    manifest = json.loads((directory / MANIFEST).read_text(encoding="utf-8"))
    if value is None:
        manifest.pop("joblib_version", None)
    else:
        manifest["joblib_version"] = value
    (directory / MANIFEST).write_text(
        json.dumps(manifest, ensure_ascii=False), encoding="utf-8"
    )


def test_the_manifest_records_the_joblib_that_wrote_the_model(bundle):
    """K73: the dump format is part of the contract, so it is written down."""
    assert bundle.manifest["joblib_version"] == joblib.__version__


def test_the_loader_refuses_a_model_written_by_another_joblib_series(
    tmp_path, config
):
    """A dump from another major.minor is refused by name, not by traceback.

    Without this the failure arrives as an unpickling error from inside
    joblib, which says nothing about which side is wrong.
    """
    directory = _build(tmp_path / "other-joblib", config)
    major = int(joblib.__version__.split(".")[0])
    _rewrite_joblib_version(directory, f"{major + 1}.0.0")

    with pytest.raises(BundleError, match="joblib"):
        load_bundle(directory)


def test_a_patch_release_of_joblib_still_loads(tmp_path, config):
    """K73 draws the line at major.minor: patches do not change the format."""
    directory = _build(tmp_path / "patch-joblib", config)
    major, minor = joblib.__version__.split(".")[:2]
    _rewrite_joblib_version(directory, f"{major}.{minor}.99")

    assert load_bundle(directory).manifest["joblib_version"].endswith(".99")


def test_the_loader_refuses_a_bundle_that_does_not_say_which_joblib_wrote_it(
    tmp_path, config
):
    directory = _build(tmp_path / "silent-joblib", config)
    _rewrite_joblib_version(directory, None)

    with pytest.raises(BundleError, match="joblib"):
        load_bundle(directory)


# --------------------------------------------------------------------------
# Fingerprints travel packed: 390 MB of a 402 MB bundle was one bit per byte
# --------------------------------------------------------------------------


def test_fingerprints_are_stored_packed_not_one_bit_per_byte(bundle_dir, bundle):
    """On disk, eight bits to the byte; in memory, the 0/1 matrix as before.

    Asserted on the stored array's own shape rather than the file size: a
    bundle small enough for a test is mostly `.npy` header, which would hide
    the difference this test exists to catch.
    """
    stored = np.load(bundle_dir / FINGERPRINTS)

    assert stored.shape == (len(SMILES), -(-N_BITS // 8)), (
        f"fingerprints.npy holds {stored.shape[1]} columns for {N_BITS} bits; "
        "it is not packed"
    )
    assert bundle.fingerprints.shape == (len(SMILES), N_BITS)
    assert set(np.unique(bundle.fingerprints)) <= {0, 1}


def test_the_loader_refuses_fingerprints_of_unstated_width(tmp_path, config):
    """Packed bytes do not carry the width; without it the matrix is a guess."""
    directory = _build(tmp_path / "unstated-width", config)
    manifest = json.loads((directory / MANIFEST).read_text(encoding="utf-8"))
    manifest.pop("fingerprint_bits", None)
    (directory / MANIFEST).write_text(
        json.dumps(manifest, ensure_ascii=False), encoding="utf-8"
    )

    with pytest.raises(BundleError, match="wide"):
        load_bundle(directory)


def test_targets_and_protein_rows_are_indexed_together(tmp_path, config):
    from scipy import sparse

    with pytest.raises(BundleError, match="indexed together"):
        save_bundle(
            tmp_path / "mismatched",
            config=config,
            model=None,
            targets=pd.DataFrame({"tid": [1, 2, 3]}),
            protein_features=sparse.csr_matrix(np.zeros((2, N_PROTEIN))),
            fingerprints=np.zeros((1, N_BITS), dtype=np.uint8),
            measurements=pd.DataFrame(),
            reliability=pd.DataFrame(),
            calibration={"per_bucket": {}},
        )


# --------------------------------------------------------------------------
# The engine
# --------------------------------------------------------------------------


def test_tanimoto_to_one_set_matches_the_pairwise_matrix():
    """The service's own Tanimoto agrees with the one the splits were built on.

    `dti.similarity` imports torch and `tanimoto_matrix` allocates an n x m
    float matrix, so the service has its own; it has to give the same numbers
    or the novelty flag would mean something different in the product than in
    the thesis.
    """
    from dti.molecules import tanimoto_matrix

    fingerprints = _fingerprints(SMILES)
    expected = tanimoto_matrix(fingerprints[[0]], fingerprints)[0]
    got = tanimoto_to_set(fingerprints[0], fingerprints)
    np.testing.assert_allclose(got, expected, atol=1e-6)


def test_an_unreadable_molecule_is_refused_rather_than_fingerprinted_as_zero():
    """All-zero bits would sail through the model as a confident profile."""
    with pytest.raises(UnreadableMolecule):
        fingerprint_query("not a molecule", n_bits=N_BITS)


def test_a_measured_molecule_is_familiar_and_gets_an_interval(bundle):
    rows, summary = predict_targets(bundle, SMILES[0])

    assert summary["novelty"] == pytest.approx(1.0), "the molecule is in the set"
    assert summary["interval_certified"] is True
    assert len(rows) == bundle.n_targets
    for row in rows:
        assert row.interval_low is not None and row.interval_high is not None
        assert row.interval_low < row.prediction < row.interval_high


def test_a_novel_molecule_gets_no_interval_instead_of_an_unmeasured_one(bundle):
    """Design rule 2: a bucket below the calibration floor shows no number."""
    rows, summary = predict_targets(bundle, FAR_AWAY)

    assert summary["novelty"] < bundle.novelty_edges[0]
    assert summary["interval_certified"] is False
    assert summary["interval_radius"] is None
    assert all(row.interval_low is None for row in rows)
    assert all(row.interval_certified is False for row in rows)


def test_both_ranking_axes_come_back_and_neither_is_the_score(bundle):
    """Family means differ by 0.72 log units, so raw values are not comparable."""
    rows, _ = predict_targets(bundle, SMILES[0])
    by_tid = {row.tid: row for row in rows}

    assert by_tid[11].standardised == pytest.approx(
        (by_tid[11].prediction - 6.0) / 0.5
    )
    assert by_tid[22].standardised == pytest.approx(
        (by_tid[22].prediction - 7.5) / 1.0
    )
    assert by_tid[33].standardised is None, "no training spread, no z-score"


def test_a_target_with_no_standardised_value_sinks_rather_than_scoring_zero(bundle):
    rows, _ = predict_targets(bundle, SMILES[0])
    ordered = rank(rows, "target_standardised")

    assert ordered[-1].tid == 33
    assert [row.tid for row in rank(rows, "raw_prediction")] == sorted(
        [row.tid for row in rows],
        key=lambda tid: -next(r.prediction for r in rows if r.tid == tid),
    )


def test_an_unknown_ranking_axis_is_refused(bundle):
    rows, _ = predict_targets(bundle, SMILES[0])
    with pytest.raises(ValueError, match="unknown ranking axis"):
        rank(rows, "confidence")


def test_the_signals_stay_separate_and_known_pairs_are_marked(bundle):
    rows, summary = predict_targets(bundle, SMILES[0])
    by_tid = {row.tid: row for row in rows}

    assert by_tid[11].known_pair is True
    assert by_tid[11].known_action_type == "INHIBITOR"
    assert by_tid[11].known_pchembl == pytest.approx(6.2)
    assert by_tid[22].known_pair is False, "a different molecule was measured there"

    assert by_tid[11].reliability_flag == RELIABLE
    assert by_tid[22].reliability_flag == GREY
    assert by_tid[33].reliability_flag == INSUFFICIENT
    assert by_tid[33].reliability_beat_rate is None
    assert summary["n_known_targets"] == 1


def test_the_evidence_panel_holds_measured_rows_only(bundle):
    query_bits = fingerprint_query(SMILES[1], n_bits=N_BITS)
    analogues = evidence_for(bundle, 11, query_bits)

    assert [a.chembl_id for a in analogues] == ["CHEMBL_B", "CHEMBL_A"], (
        "ordered by similarity to the query"
    )
    assert analogues[0].similarity == pytest.approx(1.0)
    assert [a.measured_pchembl for a in analogues] == [5.8, 6.2]
    assert evidence_for(bundle, 999, query_bits) == []


# --------------------------------------------------------------------------
# The API
# --------------------------------------------------------------------------


@pytest.fixture()
def client(bundle, monkeypatch):
    from fastapi.testclient import TestClient

    import api.main as main

    main.get_bundle.cache_clear()
    monkeypatch.setattr(main, "get_bundle", lambda: bundle)
    with TestClient(main.app) as test_client:
        yield test_client


def test_health_says_what_is_being_served(client):
    body = client.get("/health").json()
    assert body == {
        "ready": True,
        "model": "M0",
        "bundle_version": BUNDLE_VERSION,
        "n_targets": 3,
        "n_measurements": 4,
        # The client decides whether to offer the disease panel at all from
        # this one flag, so /health has to carry it (K76).
        "disease_layer": False,
        "level": 0.8,
    }


def test_every_prediction_carries_the_claim_limit(client):
    response = client.post("/api/view-a", json={"smiles": SMILES[0]})
    body = response.json()

    assert response.status_code == 200
    assert "yönü bilinmeyen bir bağlanma hipotezidir" in body["claim_limit"], (
        "K27 travels in the payload, not only in the frontend"
    )
    assert body["attribution"].startswith("Türetilmiş veriler ChEMBL")
    assert body["ranking_axes"] == ["raw_prediction", "target_standardised"]
    assert len(body["targets"]) == 3


def test_the_limits_endpoint_serves_the_measured_coverage_not_the_nominal_one(client):
    body = client.get("/api/limits").json()
    buckets = body["calibration"]["per_bucket"]

    assert body["output"] == "prediction_interval"
    assert any("negatif içermez" in line for line in body["never_claims"])
    assert any(entry["radius"] is None for entry in buckets.values())
    assert all("measured_coverage" in entry for entry in buckets.values())


def test_an_unreadable_molecule_is_a_422_with_its_reason(client):
    response = client.post("/api/view-a", json={"smiles": "not a molecule"})
    assert response.status_code == 422
    assert "RDKit" in response.json()["detail"]


def test_a_free_text_drug_name_is_not_guessed_at(client):
    response = client.post("/api/view-a", json={"molecule_chembl_id": "CHEMBL_ZZZ"})
    assert response.status_code == 404
    assert "ölçüm tablosunda yok" in response.json()["detail"]


def test_a_known_chembl_id_resolves_to_its_own_molecule(client):
    body = client.post(
        "/api/view-a", json={"molecule_chembl_id": "CHEMBL_A"}
    ).json()
    assert body["query"]["smiles"] == SMILES[0]
    assert body["query"]["n_known_targets"] == 1


def test_an_unknown_sort_axis_is_refused_by_name(client):
    response = client.post(
        "/api/view-a", json={"smiles": SMILES[0], "sort": "confidence"}
    )
    assert response.status_code == 422
    assert "tanınmıyor" in response.json()["detail"]


def test_the_evidence_panel_is_attached_only_when_asked_for(client):
    without = client.post("/api/view-a", json={"smiles": SMILES[0]}).json()
    assert "evidence" not in without["targets"][0]

    with_panel = client.post(
        "/api/view-a", json={"smiles": SMILES[0], "evidence": 2}
    ).json()
    assert len(with_panel["targets"][0]["evidence"]) <= 2


def test_a_target_outside_the_scope_is_a_404(client):
    response = client.get("/api/evidence", params={"tid": 999, "smiles": SMILES[0]})
    assert response.status_code == 404


def test_the_scope_endpoint_groups_by_family(client):
    body = client.get("/api/scope").json()
    assert body["n_targets"] == 3
    assert {row["family"] for row in body["families"]} == {
        "kinase",
        "gpcr",
        "protease",
    }


# --------------------------------------------------------------------------
# The frontend's view of the contract
# --------------------------------------------------------------------------


def _typescript_fields(interface: str) -> set[str]:
    """Field names declared on one interface in `web/src/app/api.types.ts`.

    Parsed rather than hand-copied: the point is to fail when the two sides
    drift, and a hand-copied list would drift with them.
    """
    import re

    source = (
        Path(__file__).resolve().parents[1] / "web" / "src" / "app" / "api.types.ts"
    ).read_text(encoding="utf-8")
    match = re.search(
        rf"export interface {interface} \{{(.*?)\n\}}", source, re.DOTALL
    )
    assert match, f"{interface} is not declared in api.types.ts"

    fields = set()
    for line in match.group(1).splitlines():
        line = line.strip()
        if not line or line.startswith("/") or line.startswith("*"):
            continue
        name = re.match(r"([A-Za-z_][A-Za-z0-9_]*)\??\s*:", line)
        if name:
            fields.add(name.group(1))
    return fields


@pytest.mark.parametrize(
    ("interface", "optional"),
    [
        # `evidence` and `diseases` are fetched per expanded row, so the
        # profile response does not carry them.
        ("TargetRow", {"evidence", "diseases"}),
        ("QuerySummary", set()),
        ("Analogue", set()),
    ],
)
def test_the_frontend_declares_exactly_the_fields_the_api_sends(
    client, interface, optional
):
    """A renamed field should break the build, not render as `undefined`.

    The table in View A is what a researcher decides from, so a column that
    silently goes blank is worse than a compile error. These three interfaces
    are the ones the table reads.
    """
    body = client.post(
        "/api/view-a", json={"smiles": SMILES[0], "evidence": 1}
    ).json()
    sent = {
        "TargetRow": set(body["targets"][0]),
        "QuerySummary": set(body["query"]),
        "Analogue": set(body["targets"][0]["evidence"][0]),
    }[interface]

    declared = _typescript_fields(interface)
    assert sent - declared == set(), (
        f"{interface}: the API sends fields the frontend does not declare"
    )
    assert declared - sent <= optional, (
        f"{interface}: the frontend declares fields the API does not send"
    )


# --------------------------------------------------------------------------
# The disease layer in the bundle and on the wire (K75, K76)
# --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def disease_bundle_dir(tmp_path_factory, config):
    return _build(
        tmp_path_factory.mktemp("bundle_diseases"),
        config,
        diseases=_disease_rows(),
        disease_layer=DISEASE_PROVENANCE,
    )


@pytest.fixture()
def disease_client(disease_bundle_dir, monkeypatch):
    from fastapi.testclient import TestClient

    import api.main as main

    loaded = load_bundle(disease_bundle_dir)
    main.get_bundle.cache_clear()
    monkeypatch.setattr(main, "get_bundle", lambda: loaded)
    with TestClient(main.app) as test_client:
        yield test_client


def test_a_bundle_without_the_layer_loads_and_says_so(bundle):
    assert bundle.diseases is None
    assert bundle.has_disease_layer is False
    assert bundle.manifest["disease_layer"] is None


def test_a_bundle_with_the_layer_carries_its_release(disease_bundle_dir):
    loaded = load_bundle(disease_bundle_dir)

    assert loaded.has_disease_layer
    assert len(loaded.diseases) == 3
    assert loaded.manifest["disease_layer"]["data_version"] == "26.09"


def test_a_table_without_its_release_is_refused(tmp_path, config):
    """A score with no release behind it is a number nobody can reproduce."""
    with pytest.raises(BundleError, match="travel together"):
        _build(tmp_path / "no_release", config, diseases=_disease_rows())


def test_a_release_without_its_table_is_refused(tmp_path, config):
    with pytest.raises(BundleError, match="travel together"):
        _build(tmp_path / "no_table", config, disease_layer=DISEASE_PROVENANCE)


def test_a_declared_layer_whose_table_is_gone_fails_by_name(disease_bundle_dir, tmp_path):
    """Not an empty panel later: the bundle refuses to load at all."""
    import shutil

    copy = tmp_path / "stripped"
    shutil.copytree(disease_bundle_dir, copy)
    (copy / DISEASES).unlink()

    with pytest.raises(BundleError, match=f"26.09 disease layer but has no {DISEASES}"):
        load_bundle(copy)


def test_an_undeclared_table_is_ignored(bundle_dir, tmp_path):
    """The manifest decides, not the filesystem."""
    import shutil

    copy = tmp_path / "smuggled"
    shutil.copytree(bundle_dir, copy)
    _disease_rows().to_parquet(copy / DISEASES, index=False)

    assert load_bundle(copy).diseases is None


def test_health_reports_whether_the_layer_is_there(disease_client):
    assert disease_client.get("/health").json()["disease_layer"] is True


def test_associations_come_back_sorted_by_score(disease_client):
    body = disease_client.get("/api/diseases", params={"tid": 11}).json()

    assert body["available"] is True
    assert [row["disease_name"] for row in body["associations"]] == [
        "sahte karsinom",
        "sahte lösemi",
    ]
    assert body["symbol"] == "AAA1"


def test_the_panel_says_how_many_it_is_not_showing(disease_client):
    """Twenty rows read as the whole story unless the real total is there."""
    body = disease_client.get("/api/diseases", params={"tid": 11}).json()

    assert body["n"] == 2
    assert body["n_total_in_open_targets"] == 1340


def test_every_response_carries_the_direction_warning(disease_client):
    """The design says this line appears wherever the layer appears."""
    body = disease_client.get("/api/diseases", params={"tid": 11}).json()

    assert "aktive mi inhibe mi" in body["direction_warning"]
    assert "kötüleştirebilir" in body["direction_warning"]


def test_the_source_breakdown_survives_to_the_client(disease_client):
    """CC0 platform, per-source licences: the breakdown is not decoration."""
    body = disease_client.get("/api/diseases", params={"tid": 11}).json()
    top = body["associations"][0]

    assert top["datasources"] == [
        {"id": "europepmc", "score": 0.9},
        {"id": "eva", "score": 0.7},
    ]


def test_a_target_with_no_associations_is_not_an_error(disease_client):
    body = disease_client.get("/api/diseases", params={"tid": 33}).json()

    assert body["available"] is True
    assert body["associations"] == []


def test_a_target_out_of_scope_is_a_404(disease_client):
    assert disease_client.get("/api/diseases", params={"tid": 999}).status_code == 404


def test_a_bundle_without_the_layer_answers_200_not_404(client):
    """The target exists and the service is healthy; only the layer is absent."""
    response = client.get("/api/diseases", params={"tid": 11})

    assert response.status_code == 200
    body = response.json()
    assert body["available"] is False
    assert body["associations"] == []
    assert "15_pull_disease_layer" in body["reason"]


def test_the_response_never_blends_the_score_with_the_prediction(disease_client):
    """Two kinds of evidence; a combined field would be the first step wrong."""
    body = disease_client.get("/api/diseases", params={"tid": 11}).json()
    keys = set(body) | set(body["associations"][0])

    for forbidden in ("prediction", "combined", "overall", "pchembl", "rank_score"):
        assert not any(forbidden in key for key in keys), forbidden


def test_health_names_an_unexpected_failure_instead_of_throwing(monkeypatch):
    """The image once started clean and then threw OSError on every request.

    LightGBM links against OpenMP and python:slim does not carry it, so
    `load_bundle` raised `OSError: libgomp.so.1: ...` -- not a BundleError.
    /health answered 500, which on a projector says only that something
    broke. It has to name the thing.
    """
    from fastapi.testclient import TestClient

    import api.main as main

    main.get_bundle.cache_clear()

    def explode():
        raise OSError("libgomp.so.1: cannot open shared object file")

    monkeypatch.setattr(main, "get_bundle", explode)
    with TestClient(main.app) as client:
        response = client.get("/health")

    assert response.status_code == 200
    body = response.json()
    assert body["ready"] is False
    assert body["reason_kind"] == "unexpected"
    assert "libgomp" in body["reason"]


def test_a_missing_bundle_still_reads_as_a_bundle_problem(bundle_dir, monkeypatch):
    """The widened catch must not swallow the case it already handled well."""
    from fastapi.testclient import TestClient

    import api.main as main

    main.get_bundle.cache_clear()

    def explode():
        raise BundleError("no service bundle at /app/data/service; run scripts/14_...")

    monkeypatch.setattr(main, "get_bundle", explode)
    with TestClient(main.app) as client:
        body = client.get("/health").json()

    assert body["ready"] is False
    assert "reason_kind" not in body, "a bundle problem is not 'unexpected'"
    assert "14_" in body["reason"]
