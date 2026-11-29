"""Run tables: merging a partial rerun, and rendering shared report sections.

`07_baselines.py` and `08_m0.py` both accept `--regimes`, and both used to end
with a plain `to_parquet` of whatever they had just computed. A partial rerun
therefore destroyed every regime it did not touch -- and a partial rerun is
exactly how a metric gets added after the fact, which is what happened to the
R3 RMSE variants. Merging on the run's identity keys makes that safe.

Both also report the same RMSE-variant diagnostic, so its table is rendered
here rather than written twice.
"""

from __future__ import annotations

from pathlib import Path
from collections.abc import Sequence

import numpy as np
import pandas as pd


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
    """
    if "b1_fallback_share" not in baselines.columns:
        return sorted(baselines["regime"].unique())
    share = baselines.groupby("regime")["b1_fallback_share"].max()
    return sorted(share.index[share.fillna(0.0) > 0])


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
