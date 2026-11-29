"""M0: the classical rival. ECFP4 + k-mer protein features + gradient boosting.

M0 is not a formality. It is the model that could plausibly beat the language
models, and if it does, that is the thesis's finding rather than its failure.
So it gets real features on both sides rather than a token representation.

* **Molecule:** ECFP4, 2048 bits, the same fingerprints the R2/R4b splits were
  built from -- reused rather than recomputed, so the features and the splits
  cannot drift apart.
* **Protein:** amino-acid composition (20) plus 3-mer counts, both as
  frequencies rather than raw counts, so a 600-residue domain is not
  systematically larger-valued than a 200-residue one. Domain length varies
  by family, so raw counts would smuggle family identity into every feature.

**The k-mer vocabulary is all 20^3 = 8000 possible 3-mers, not the ones
observed.** Deriving it from the data would mean the feature space depends on
the test targets' sequences -- a transductive assumption that is awkward to
defend in R3, where the whole point is that those targets were never seen.
Fixing the vocabulary a priori costs 105 always-empty columns (7,895 of the
8,000 actually occur) and removes the question entirely.

Features are assembled sparsely: ~321 non-zeros per row against 10,068
columns, so the dense form would be 11 GB while the sparse form is under
800 MB for the whole dataset.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy import sparse

# The 20 standard amino acids, in a fixed order so a column index means the
# same thing across runs.
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
KMER_K = 3


def kmer_vocabulary(k: int = KMER_K) -> dict[str, int]:
    """Every possible k-mer over the standard alphabet, in fixed order."""
    return {
        "".join(letters): i
        for i, letters in enumerate(product(AMINO_ACIDS, repeat=k))
    }


def amino_acid_composition(sequences: list[str]) -> np.ndarray:
    """Fraction of each amino acid, one row per sequence."""
    index = {aa: i for i, aa in enumerate(AMINO_ACIDS)}
    out = np.zeros((len(sequences), len(AMINO_ACIDS)), dtype=np.float32)
    for row, sequence in enumerate(sequences):
        if not sequence:
            continue
        for residue in sequence:
            position = index.get(residue)
            if position is not None:   # non-standard residues are ignored
                out[row, position] += 1.0
        total = out[row].sum()
        if total:
            out[row] /= total
    return out


def kmer_frequencies(
    sequences: list[str], k: int = KMER_K, vocabulary: dict[str, int] | None = None
) -> sparse.csr_matrix:
    """Sparse k-mer frequency matrix, one row per sequence.

    Frequencies, not counts: domain length differs systematically between
    families, so counts would encode length -- and therefore family -- in
    every column.
    """
    vocabulary = vocabulary or kmer_vocabulary(k)
    indptr = [0]
    indices: list[int] = []
    data: list[float] = []

    for sequence in sequences:
        windows = [sequence[i : i + k] for i in range(len(sequence) - k + 1)]
        counts: dict[int, float] = {}
        for window in windows:
            position = vocabulary.get(window)
            if position is not None:   # skips windows with non-standard residues
                counts[position] = counts.get(position, 0.0) + 1.0
        total = sum(counts.values())
        for position in sorted(counts):
            indices.append(position)
            data.append(counts[position] / total if total else 0.0)
        indptr.append(len(indices))

    return sparse.csr_matrix(
        (
            np.asarray(data, dtype=np.float32),
            np.asarray(indices, dtype=np.int32),
            np.asarray(indptr, dtype=np.int64),
        ),
        shape=(len(sequences), len(vocabulary)),
    )


def protein_features(sequences: list[str], k: int = KMER_K) -> sparse.csr_matrix:
    """Composition and k-mer frequencies side by side, one row per target."""
    composition = sparse.csr_matrix(amino_acid_composition(sequences))
    return sparse.hstack([composition, kmer_frequencies(sequences, k)], format="csr")


def assemble_rows(
    fingerprints: np.ndarray | sparse.csr_matrix,
    protein: sparse.csr_matrix,
    compound_index: np.ndarray,
    target_index: np.ndarray,
) -> sparse.csr_matrix:
    """One sparse row per measurement: its molecule's bits, its target's features.

    Built once for the whole dataset and then row-sliced per split: CSR row
    slicing is cheap, while rebuilding this for each of 65 splits would
    dominate the runtime.

    `fingerprints` may be the dense bit array or an already-sparse copy of it.
    The distinction is not cosmetic: densifying 190,339 x 2048 bits into CSR
    costs ~3.2 s, which is invisible when this is called once per split and
    ruinous when it is called once per query. D6' scores one query per held-out
    positive, so it sparsifies once and passes the CSR in.
    """
    if len(compound_index) != len(target_index):
        raise ValueError("compound and target index arrays must be the same length")
    molecule = (
        fingerprints.tocsr()        # a no-op when it already is CSR
        if sparse.issparse(fingerprints)
        else sparse.csr_matrix(fingerprints)
    )
    return sparse.hstack(
        [molecule[compound_index], protein[target_index]], format="csr"
    )


def feature_names(n_molecule_bits: int, k: int = KMER_K) -> list[str]:
    """Column names, for reading LightGBM's importances back."""
    names = [f"ecfp4_{i}" for i in range(n_molecule_bits)]
    names += [f"aa_{aa}" for aa in AMINO_ACIDS]
    names += [f"kmer_{mer}" for mer in kmer_vocabulary(k)]
    return names


def fit_gbm(
    X_train: sparse.csr_matrix,
    y_train: np.ndarray,
    params: dict,
    *,
    seed: int,
):
    """Fit LightGBM with parameters fixed in advance.

    No early stopping and no hyperparameter search: both would have to read a
    validation set, and the validation set is what M0 is scored on. M0 is
    therefore untuned, exactly like the baselines, and that is stated with its
    results -- if M0 were to beat M1, a fair rematch would mean tuning both.
    """
    import lightgbm as lgb

    model = lgb.LGBMRegressor(random_state=seed, **params)
    model.fit(X_train, y_train)
    return model


@dataclass(frozen=True)
class DesignMatrix:
    """M0's assembled rows plus the pieces they were assembled from.

    The pieces are kept because the stage-8 substitution tests have to
    reassemble a handful of rows against a *different* target, and rebuilding
    them from the same `fingerprints` and `protein` arrays is the only way to
    be sure the swapped rows are built exactly like the real ones.
    """

    X: "sparse.csr_matrix"
    fingerprints: np.ndarray
    protein: "sparse.csr_matrix"
    compound_index: np.ndarray
    target_index: np.ndarray


def build_design_matrix(config, data) -> DesignMatrix:
    """One sparse row per measurement, built once for the whole dataset.

    Rebuilt per split would dominate the runtime; CSR row slicing is cheap, so
    the matrix is assembled once and sliced 65 times.
    """
    interim = config.path("interim")
    settings = config["models"]["m0_classical"]

    fingerprints = np.load(interim / "fingerprints.npy")
    # The same fingerprint file the R2/R4b splits were built from: reusing it
    # means the features and the splits cannot drift apart.
    molecule_pos = {
        s: i for i, s in enumerate(sorted(data["canonical_smiles"].unique()))
    }
    if len(molecule_pos) != len(fingerprints):
        raise ValueError(
            f"fingerprints.npy has {len(fingerprints)} rows but the dataset has "
            f"{len(molecule_pos)} distinct molecules; re-run 05_build_splits.py"
        )

    targets = data.drop_duplicates("tid").sort_values("tid")
    protein = protein_features(
        targets["domain_sequence"].tolist(), settings["kmer_k"]
    )
    target_pos = {int(t): i for i, t in enumerate(targets["tid"])}

    compound_index = data["canonical_smiles"].map(molecule_pos).to_numpy(np.int64)
    target_index = data["tid"].map(target_pos).to_numpy(np.int64)

    return DesignMatrix(
        X=assemble_rows(fingerprints, protein, compound_index, target_index),
        fingerprints=fingerprints,
        protein=protein,
        compound_index=compound_index,
        target_index=target_index,
    )
