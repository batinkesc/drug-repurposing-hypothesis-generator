"""The disease layer's one load-bearing guard: a mapping that verifies.

`mapIds` is a search endpoint. Asked for an accession it does not know, it
answers with its best guesses rather than with nothing, and every one of
those guesses produces a perfectly well-formed row. Accepting one would hang
another gene's diseases on a target, and no check downstream could tell --
the score, the disease name and the therapeutic area would all look right.

So the claim pinned here is a negative one: an unverified hit is dropped,
even when it is the only hit and even when it is ranked first.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load_script(name: str):
    """Scripts start with a digit, so they are loaded by path."""
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), SCRIPTS / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


layer = load_script("15_pull_disease_layer.py")


def hit(ensembl: str, symbol: str, accessions: list[str], source="uniprot_swissprot"):
    return {
        "id": ensembl,
        "object": {
            "id": ensembl,
            "approvedSymbol": symbol,
            "proteinIds": [{"id": a, "source": source} for a in accessions],
        },
    }


def test_an_exact_swissprot_match_is_accepted():
    found = layer.verified_gene("P00519", [hit("ENSG00000097007", "ABL1", ["P00519"])])

    assert found == {
        "accession": "P00519",
        "ensembl_id": "ENSG00000097007",
        "approved_symbol": "ABL1",
    }


def test_a_near_match_is_dropped_rather_than_guessed_at():
    """The failure this guard exists for: a plausible gene for a wrong id."""
    found = layer.verified_gene("P00519", [hit("ENSG00000146648", "EGFR", ["P00533"])])

    assert found is None


def test_the_top_hit_does_not_win_on_rank_alone():
    hits = [
        hit("ENSG00000146648", "EGFR", ["P00533"]),  # ranked first, wrong
        hit("ENSG00000097007", "ABL1", ["P00519"]),  # ranked second, right
    ]

    assert layer.verified_gene("P00519", hits)["approved_symbol"] == "ABL1"


def test_a_hit_without_protein_ids_cannot_verify():
    assert layer.verified_gene("P00519", [hit("ENSG00000097007", "ABL1", [])]) is None


def test_a_protein_id_from_another_source_does_not_count():
    """Only Swiss-Prot ids are the accession our targets are keyed on."""
    hits = [hit("ENSG00000097007", "ABL1", ["P00519"], source="uniprot_trembl")]

    assert layer.verified_gene("P00519", hits) is None


def test_no_hits_at_all_is_simply_unmapped():
    assert layer.verified_gene("Q99999ZZ", []) is None
    assert layer.verified_gene("Q99999ZZ", None) is None


def test_turning_verification_off_takes_the_top_hit():
    """`require_exact_uniprot: false` exists; this is what it costs."""
    hits = [hit("ENSG00000146648", "EGFR", ["P00533"])]

    found = layer.verified_gene("P00519", hits, exact_only=False)

    assert found["approved_symbol"] == "EGFR", "the wrong gene, which is the point"


def test_the_score_and_the_prediction_are_never_combined_in_the_schema():
    """The design forbids a blended rank; the query does not even fetch one.

    Pinned on the query text because that is where the temptation would
    first appear -- an `overallScore`-style field pulled in "for ranking".
    """
    assert "associatedDiseases" in layer.DISEASE_QUERY
    assert "datasourceScores" in layer.DISEASE_QUERY
    for forbidden in ("prediction", "pchembl", "activity"):
        assert forbidden not in layer.DISEASE_QUERY.lower()
