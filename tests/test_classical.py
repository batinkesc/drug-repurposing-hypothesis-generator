"""M0 feature construction.

The claims being pinned: frequencies do not encode length, the vocabulary does
not depend on the data, and a row carries its own molecule's bits next to its
own target's features. The last one is the dangerous claim -- if the row
assembly were indexed wrongly, every feature vector would describe a different
pair and the model would still train happily.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from dti.classical import (
    AMINO_ACIDS,
    amino_acid_composition,
    assemble_rows,
    feature_names,
    kmer_frequencies,
    kmer_vocabulary,
    protein_features,
)


def test_vocabulary_is_every_possible_kmer():
    """Fixed a priori, so the feature space never depends on which targets are
    in the dataset -- the point of which is R3, where test targets are unseen."""
    vocabulary = kmer_vocabulary(3)
    assert len(vocabulary) == 20**3 == 8000
    assert vocabulary["AAA"] == 0
    assert vocabulary["YYY"] == 7999
    # Order is deterministic across calls.
    assert kmer_vocabulary(3) == vocabulary


def test_composition_sums_to_one():
    comp = amino_acid_composition(["AAAC", "ACDEFGHIKLMNPQRSTVWY"])
    assert np.allclose(comp.sum(axis=1), 1.0)
    assert comp[0, AMINO_ACIDS.index("A")] == pytest.approx(0.75)
    assert comp[0, AMINO_ACIDS.index("C")] == pytest.approx(0.25)


def test_composition_is_length_invariant():
    """A 600-residue domain and a 200-residue one of the same makeup must look
    identical. Domain length differs systematically between families, so a
    length-sensitive feature would smuggle family identity into the model."""
    short = amino_acid_composition(["AC"])
    long = amino_acid_composition(["ACACACACACACACAC"])
    assert np.allclose(short, long)


def test_kmer_frequencies_sum_to_one_and_are_length_invariant():
    short = kmer_frequencies(["ACDACD"], 3)
    long = kmer_frequencies(["ACDACDACDACD"], 3)
    assert short.sum() == pytest.approx(1.0)
    assert long.sum() == pytest.approx(1.0)
    # The same cyclic sequence, so the frequency profile is nearly identical.
    assert set(short.indices) <= set(long.indices)


def test_kmer_counts_the_right_windows():
    matrix = kmer_frequencies(["AAAA"], 3)
    vocabulary = kmer_vocabulary(3)
    # "AAAA" contains AAA twice and nothing else, so one column holds all mass.
    assert matrix.nnz == 1
    assert matrix[0, vocabulary["AAA"]] == pytest.approx(1.0)


def test_non_standard_residues_are_ignored_not_crashing():
    """ChEMBL sequences can carry X or U; they must not raise and must not
    silently shift every later column."""
    comp = amino_acid_composition(["AXC"])
    assert comp.sum() == pytest.approx(1.0)
    assert comp[0, AMINO_ACIDS.index("A")] == pytest.approx(0.5)
    matrix = kmer_frequencies(["AXCAAA"], 3)
    assert np.isfinite(matrix.data).all()


def test_empty_sequence_does_not_divide_by_zero():
    comp = amino_acid_composition([""])
    assert np.isfinite(comp).all()
    assert comp.sum() == 0.0
    matrix = kmer_frequencies([""], 3)
    assert matrix.nnz == 0


def test_protein_features_width():
    matrix = protein_features(["ACDEFGHIK", "WYWYWYWY"], 3)
    assert matrix.shape == (2, 20 + 8000)


def test_assembled_row_carries_its_own_molecule_and_target():
    """The indexing claim. Row 2 below is (compound 0, target 1); its molecule
    block must equal fingerprint 0 and its protein block target 1's features."""
    fingerprints = np.array([[1, 0, 1], [0, 1, 0]], dtype=np.uint8)
    protein = sparse.csr_matrix(
        np.array([[0.5, 0.5], [0.25, 0.75]], dtype=np.float32)
    )
    compound_index = np.array([0, 1, 0])
    target_index = np.array([0, 0, 1])

    rows = assemble_rows(fingerprints, protein, compound_index, target_index)
    dense = rows.toarray()
    assert dense.shape == (3, 5)
    assert dense[2, :3].tolist() == [1.0, 0.0, 1.0]        # compound 0's bits
    assert dense[2, 3:].tolist() == [0.25, 0.75]           # target 1's features
    assert dense[1, :3].tolist() == [0.0, 1.0, 0.0]        # compound 1's bits
    assert dense[1, 3:].tolist() == [0.5, 0.5]             # target 0's features


def test_assemble_rejects_mismatched_index_lengths():
    with pytest.raises(ValueError, match="same length"):
        assemble_rows(
            np.zeros((2, 3), dtype=np.uint8),
            sparse.csr_matrix(np.zeros((2, 2), dtype=np.float32)),
            np.array([0, 1]),
            np.array([0]),
        )


def test_feature_names_line_up_with_the_matrix_width():
    names = feature_names(2048, 3)
    assert len(names) == 2048 + 20 + 8000
    assert names[0] == "ecfp4_0"
    assert names[2048] == "aa_A"
    assert names[2068] == "kmer_AAA"
