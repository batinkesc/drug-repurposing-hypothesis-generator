"""Run tables: merging a partial rerun, and rendering shared report sections.

`07_baselines.py` and `08_m0.py` both accept `--regimes`, and both used to end
with a plain `to_parquet` of whatever they had just computed. A partial rerun
therefore destroyed every regime it did not touch -- and a partial rerun is
exactly how a metric gets added after the fact, which is what happened to the
R3 RMSE variants. Merging on the run's identity keys makes that safe.

Both also report the same RMSE-variant diagnostic, so its table is rendered
here rather than written twice.

The same failure has a second form, one layer up: the validation pass and the
test pass share `(regime, seed, model)`, so merging the test runs into the
validation file would replace every validation row with its test counterpart.
A partial rerun can be repeated; the test set is opened once, so that loss
would be permanent. `runs_file` therefore gives each fold its own file (K74).
"""

from __future__ import annotations

import re
from pathlib import Path
from collections.abc import Sequence

import numpy as np
import pandas as pd


SPLIT_PATTERN = re.compile(r"^(?P<regime>.+)_seed(?P<seed>\d+)\.parquet$")


def discover_splits(
    splits_dir: Path, regimes=None, seeds=None
) -> list[tuple[str, int, Path]]:
    """Every split file on disk, optionally narrowed to some regimes or seeds.

    Driven by what is in the directory rather than by a list in the script: a
    regime added to `05_build_splits.py` is then scored without touching the
    model scripts, and a regime missing from disk is a visibly shorter run
    rather than a silent omission.
    """
    found = []
    for path in sorted(splits_dir.glob("*.parquet")):
        match = SPLIT_PATTERN.match(path.name)
        if not match:
            continue
        regime, seed = match["regime"], int(match["seed"])
        if regimes and regime not in regimes:
            continue
        if seeds and seed not in seeds:
            continue
        found.append((regime, seed, path))
    return found


def runs_file(interim: Path, stem: str, fold: str) -> Path:
    """Where the `fold` pass of `stem` records its runs.

    Validation and test write to different files on purpose. Their rows share
    the identity keys `merge_runs` matches on, so one file would mean the test
    pass silently replacing the validation numbers -- and the test set is
    opened exactly once, so there would be no second chance to recompute them.

    It also makes "has the test been opened?" a question answered by looking
    at the directory rather than by reading a column.
    """
    if fold not in ("val", "test"):
        raise ValueError(f"unknown fold {fold!r}; expected 'val' or 'test'")
    return interim / f"{stem}_runs{'' if fold == 'val' else '_test'}.parquet"


def merge_runs(
    path: Path, new: pd.DataFrame, keys: Sequence[str]
) -> pd.DataFrame:
    """Rows in `new` replace rows with the same keys; the rest are kept.

    Columns present in only one of the two frames survive, filled with NaN for
    the rows that lack them -- so adding a metric to one regime does not have to
    mean refitting the others.
    """
    keys = list(keys)
    if not path.exists():
        return new.sort_values(keys).reset_index(drop=True)

    old = pd.read_parquet(path)
    missing = [key for key in keys if key not in old.columns]
    if missing:
        raise ValueError(f"{path} has no {missing} column(s); refusing to merge")

    replaced = pd.MultiIndex.from_frame(old[keys]).isin(
        pd.MultiIndex.from_frame(new[keys])
    )
    merged = pd.concat([old.loc[~replaced], new], ignore_index=True)
    return merged.sort_values(keys).reset_index(drop=True)


def regimes_with_unseen_targets(baselines: pd.DataFrame) -> list[str]:
    """Regimes whose evaluation fold contained a target the model never saw.

    Read off `b1_fallback_share`, which B1 already records: it is the share of
    evaluation rows whose target had no training mean to look up, so it is
    above zero exactly when the fold has unseen targets.

    This, not the regime's name, is the condition under which the RMSE variants
    say anything. The decomposition answers "is the level wrong or the
    ranking?", and a level can only be systematically wrong about targets the
    model has not seen. R4's *validation* fold is drawn from the training
    families on purpose, so its variants report a shift of ~0 and a slope of
    ~1 -- thirty rows of noise. R4's *test* fold is the out-of-family one, and
    this same filter lets those rows through by itself once it is opened.

    It is a filter on reporting rather than on computing: the variants cost one
    `polyfit`, so they are always computed and stored, and deciding later what
    to show never means refitting a model.

    **What this detects and what it does not.** It sees the target axis only.
    R2 passes it, but on 0.06% of rows -- a handful of targets whose every
    measurement involves a held-out compound -- not because R2 is a
    target-holdout regime. R2's variants are worth showing anyway, since its
    validation fold is 100% held-out *compounds* and the decomposition
    describes that shift just as well. So the filter returns the right set
    ({R2, R3} on validation, and R4 as well once the out-of-family test fold
    is opened), and for R2 it returns it by luck. The honest fix is a recorded
    per-run shift share on both axes; it is not worth a refit of three models
    to change which rows a diagnostic table prints, so it is written down here
    instead and belongs with the stage-8 work that opens the test set.
    """
    if "b1_fallback_share" not in baselines.columns:
        return sorted(baselines["regime"].unique())
    share = baselines.groupby("regime")["b1_fallback_share"].max()
    return sorted(share.index[share.fillna(0.0) > 0])


def paired_rmse_cell(
    left: pd.DataFrame, right: pd.DataFrame, baseline: str = "B1_target_mean"
) -> str:
    """`left` minus `right` on the same seed, averaged, plus the seeds left wins.

    Returns the cell's contents without the surrounding pipes, so a caller can
    place it anywhere in a row.

    Comparing two means over seeds carries the between-split difficulty
    variation with it: in R3 the seeds spread by +-0.06 RMSE because which
    target clusters got held out changes how hard the fold is. That spread
    swamps a 0.02 margin. Subtracting within a seed removes it, and the win
    count says whether what is left is consistent or a coin flip.

    When `right` is a baseline table, B1 is the comparator rather than the
    best of B1-B3, because picking the winning baseline after seeing the
    numbers makes the floor a little lower than any single baseline really is.
    """
    if "baseline" in right.columns:
        right = right[right["baseline"] == baseline]
    paired = left.merge(right, on="seed", suffixes=("_left", "_right"))
    if paired.empty:
        return "—"
    difference = paired["rmse_left"] - paired["rmse_right"]
    wins = int((difference < 0).sum())
    marker = "**" if difference.mean() < 0 else ""
    return f"{marker}{difference.mean():+.3f}{marker} ({wins}/{len(difference)})"


LABELS = {"regime": "Rejim", "baseline": "Taban", "model": "Model"}
HEADINGS = ["ham", "kaydırılmış", "kalibre", "kayma", "eğim"]
COLUMNS = [
    "rmse_raw",
    "rmse_mean_shifted",
    "rmse_linear_calibrated",
    "calibration_shift",
    "calibration_slope",
]


def calibration_section(
    runs: pd.DataFrame,
    group: Sequence[str] = ("regime",),
    regimes: Sequence[str] | None = None,
) -> list[str]:
    """Raw vs mean-shifted vs oracle-calibrated RMSE, where it was computed.

    This is the question a bare RMSE cannot answer. A model can rank pairs
    correctly and still score worse than a constant predictor, if it puts the
    whole set of predictions at the wrong level -- and for a repurposing tool,
    whose output is a ranked list, that failure is survivable while a broken
    ranking is not.

    Both corrected columns use the evaluation set's own statistics. They are
    oracles, not models: no deployable system can compute them.
    """
    if "rmse_mean_shifted" not in runs.columns:
        return []
    available = runs[np.isfinite(runs["rmse_mean_shifted"])]
    if regimes is not None:
        available = available[available["regime"].isin(list(regimes))]
    if available.empty:
        return []

    lines = [
        "",
        "## Hatanın ne kadarı seviye, ne kadarı sıralama",
        "",
        "`kaydırılmış`: tahminlerin ortalaması değerlendirme kümesinin",
        "ortalamasına taşınmış hâli. `kalibre`: tahminlere en iyi doğrusal",
        "dönüşüm uygulanmış hâli. **İkisi de kâhin** — düzeltmeyi",
        "değerlendirme kümesinin kendisinden alıyorlar, yani kurulabilir bir",
        "model değil, teşhis. Bir model sıralamayı doğru yapıp seviyeyi",
        "kaçırabilir; sabit tahminden kötü bir RMSE bunu ayırt etmiyor, bu",
        "tablo ayırt ediyor.",
        "",
        "Tabloda yalnızca doğrulama kümesi eğitimden kaymış rejimler var: R2",
        "(bileşikler dışarıda) ve R3 (hedefler dışarıda). R1 ve R4'ün",
        "doğrulama kümeleri eğitim dağılımından geliyor, yani ayrıştırılacak",
        "bir kayma yok — R4'ün aile dışı **test** kümesi açıldığında",
        "satırları kendiliğinden görünecek.",
        "",
        "| " + " | ".join([LABELS.get(c, c) for c in group] + HEADINGS) + " |",
        "| " + " | ".join(["---"] * (len(group) + len(HEADINGS))) + " |",
    ]
    for key, subset in available.groupby(list(group), sort=True):
        cells = list(key) if isinstance(key, tuple) else [key]
        for column in COLUMNS:
            value = float(subset[column].mean())
            cells.append(f"{value:.3f}" if np.isfinite(value) else "—")
        lines.append("| " + " | ".join(str(cell) for cell in cells) + " |")
    return lines
