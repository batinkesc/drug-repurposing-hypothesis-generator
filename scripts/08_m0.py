"""M0: ECFP4 + k-mer protein features + LightGBM, on every regime and seed.

Stage 7, part two. M0 is the rival, not a formality: a gradient-boosted model
on fingerprints and k-mer counts is a strong DTI baseline, and if it beats the
frozen language-model pipeline then that is the thesis's finding. So it gets
real features on both sides and is reported next to B1-B3 on the same footing.

Same two rules as the baselines:

* **The test set stays shut.** Scored on validation; `--test` needs the
  explicit unlock flag.
* **Refitted per regime**, on that regime's training rows only.

* **On R4's test layer M0 is fitted twice (K68).** M1 stops early on one
  whole training family there, so it trains on three families. "M0" keeps
  all four (comparable with validation); "M0_matched" is refitted on exactly
  M1's fitting rows, from the same `inner.stopping_split` call, and is the
  paired comparison.

And one more: **M0 is untuned.** Its parameters are fixed in the config, with
no early stopping and no search, because both would have to read the
validation set that M0 is scored on. The baselines are untuned for the same
reason, so the comparison is like-for-like.

Outputs:
    reports/tables/10_m0.md
    data/interim/m0_runs.parquet

Usage::

    python scripts/08_m0.py
    python scripts/08_m0.py --regimes R1 R3 --seeds 0
    python scripts/08_m0.py --report-only
    python scripts/08_m0.py --test --unlock-test-set-i-mean-it
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.classical import build_design_matrix, fit_gbm  # noqa: E402
from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.inner import family_codes, inner_grouping_for, stopping_split  # noqa: E402
from dti.metrics import aggregate_seeds, evaluate  # noqa: E402
from dti.runs import (  # noqa: E402
    calibration_section,
    discover_splits,
    paired_rmse_cell,
    regimes_with_unseen_targets,
    merge_runs,
    runs_file,
)

def needs_matched_refit(regime: str, fold: str, settings: dict) -> bool:
    """Whether K68's second, M1-matched M0 fit applies to this split."""
    matched = settings.get("matched_refit") or {}
    return fold in matched.get("folds", ()) and any(
        regime.startswith(prefix) for prefix in matched.get("regimes", ())
    )


def matched_fit_rows(
    regime: str,
    fold: str,
    seed: int,
    train_rows: np.ndarray,
    families: np.ndarray,
    head: dict,
) -> tuple[np.ndarray, np.ndarray, str]:
    """M1's (fitting, stopping) rows for this split, and the grouping used.

    The same `stopping_split` call `09_m1.py` makes, with the same seed and the
    same test-layer grouping. Only the family key is supplied: a matched
    regime whose grouping needs anything else is refused, not approximated.
    """
    grouping = inner_grouping_for(regime, head, fold)
    groups = {"family": family_codes(families)}
    if grouping not in ("random", *groups):
        raise SystemExit(
            f"{regime}: matched M0 refit needs inner grouping {grouping!r}, "
            "which 08_m0.py does not build; only 'family' is supported (K68)"
        )
    fit_rows, stop_rows = stopping_split(train_rows, groups, grouping, head, seed)
    return fit_rows, stop_rows, grouping


def matched_section(runs: pd.DataFrame) -> list[str]:
    """Four-family M0 next to three-family M0, where K68 produced both."""
    if "model" not in runs.columns:
        return []
    matched = runs[runs["model"] == "M0_matched"]
    if matched.empty:
        return []
    plain = runs[runs["model"] == "M0"]
    lines = [
        "",
        "## R4 test katmanı: üç aileli M0 (K68)",
        "",
        "M1'in R4 test katmanındaki durdurma kümesi bütün bir eğitim ailesi,",
        "yani M1 üç aileyle eğitiliyor. `M0_matched` aynı fit satırlarında",
        "yeniden fit edilen M0 — M1 ile **eşleşmiş** karşılaştırma bu",
        "(`11_m1.md`). `M0` dört aileli olan, doğrulamayla kıyaslanabilir.",
        "`3−4` kolonu bir aileyi kaybetmenin M0'a maliyeti, tohum tohum.",
        "",
        "| Rejim | M0 (4 aile) | M0_matched (3 aile) | 3−4 | durdurma aileleri |",
        "| --- | --- | --- | --- | --- |",
    ]
    for regime in sorted(matched["regime"].unique()):
        three = matched[matched["regime"] == regime]
        four = plain[plain["regime"] == regime]
        stops = (
            ", ".join(sorted(set(three["stop_family"].dropna().astype(str))))
            if "stop_family" in three.columns
            else "—"
        )
        lines.append(
            f"| {regime} | "
            + (f"{four['rmse'].mean():.3f}" if not four.empty else "—")
            + f" | {three['rmse'].mean():.3f} | "
            + (paired_rmse_cell(three, four) if not four.empty else "—")
            + f" | {stops or '—'} |"
        )
    return lines


def write_report(runs: pd.DataFrame, baselines: pd.DataFrame | None, config) -> Path:
    settings = config["models"]["m0_classical"]
    all_runs = runs
    if "model" in runs.columns:
        # The main table is the plain M0; M0_matched gets its own section, or
        # the two would be averaged into a number that is neither.
        runs = runs[runs["model"] == "M0"]
    params = settings["params"]
    lines = [
        "# M0 — klasik rakip / the classical rival",
        "",
        "Generated by `scripts/08_m0.py`.",
        "",
        "ECFP4 (2.048 bit) + amino asit kompozisyonu (20) + 3-mer frekansları",
        "(8.000) → LightGBM. Toplam 10.068 özellik, satır başına ~321 sıfırdan",
        "farklı değer.",
        "",
        "**M0 bir formalite değil.** Parmak izleri ve k-mer sayımları üzerine",
        "gradyan artırma, DTI'da güçlü bir temel; M1'i geçerse bu tezin",
        "başarısızlığı değil **bulgusu** olur. O yüzden iki tarafta da gerçek",
        "özellik alıyor ve B1–B3'le aynı zeminde raporlanıyor.",
        "",
        "**M0 ayarlanmadı.** Parametreler config'de sabit, erken durdurma yok,",
        "arama yok — ikisi de M0'ın skorlandığı doğrulama kümesini okumak",
        "zorunda kalırdı. Taban çizgileri de aynı sebepten ayarsız, yani",
        "karşılaştırma eşit koşullarda.",
        "",
        f"`n_estimators={params['n_estimators']}`, "
        f"`learning_rate={params['learning_rate']}`, "
        f"`num_leaves={params['num_leaves']}`, "
        f"`min_child_samples={params['min_child_samples']}`, "
        f"`feature_fraction={params['feature_fraction']}`, "
        f"`lambda_l2={params['lambda_l2']}`",
        "",
        "## Sonuçlar / Results",
        "",
        "Doğrulama kümesi, tohumlar arasında ortalama ± standart sapma.",
        "",
    ]

    if baselines is not None:
        lines += [
            "`en iyi taban` kolonu, o rejimdeki en iyi B1/B2/B3 RMSE'si;",
            "`fark` negatifse M0 tabanı geçiyor.",
            "",
            "`eşleşmiş B1` kolonu aynı karşılaştırmayı **tohum tohum** yapıyor:",
            "her tohumda M0'ın RMSE'sinden o tohumun B1'inin RMSE'si çıkarılıp",
            "ortalaması alınıyor, yanında M0'ın kazandığı tohum sayısı. Bölmeler",
            "arası zorluk farkı (R3'te tohumlar arası yayılım ±0,06) bu şekilde",
            "düşüyor; `fark` kolonundaki ortalamalar farkı onu taşımaya devam",
            "ediyor. Küçük bir farkı okumak için bakılacak kolon bu.",
            "",
            "| Rejim | M0 RMSE | MAE | Pearson | Spearman | en iyi taban | fark "
            "| eşleşmiş B1 |",
            "| --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
    else:
        lines += [
            "| Rejim | M0 RMSE | MAE | Pearson | Spearman |",
            "| --- | --- | --- | --- | --- |",
        ]

    for regime in sorted(runs["regime"].unique()):
        subset = runs[runs["regime"] == regime]
        agg = aggregate_seeds(
            [
                {k: v for k, v in row.items() if isinstance(v, (int, float))}
                for row in subset.to_dict("records")
            ]
        )

        def cell(metric: str) -> str:
            mean, std = agg.get(f"{metric}_mean"), agg.get(f"{metric}_std")
            if mean is None or not np.isfinite(mean):
                return "nan"
            return (
                f"{mean:.3f} ± {std:.3f}" if std and np.isfinite(std) else f"{mean:.3f}"
            )

        row = (
            f"| {regime} | {cell('rmse')} | {cell('mae')} | {cell('pearson')} "
            f"| {cell('spearman')} "
        )
        if baselines is not None:
            best = baselines[baselines["regime"] == regime]
            if best.empty:
                row += "| — | — | — |"
            else:
                floor = best.groupby("baseline")["rmse"].mean().min()
                delta = agg["rmse_mean"] - floor
                marker = "**" if delta < 0 else ""
                row += f"| {floor:.3f} | {marker}{delta:+.3f}{marker} "
                row += f"| {paired_rmse_cell(subset, best)} |"
        lines.append(row + "|" if baselines is None else row)

    lines += calibration_section(
        runs,
        regimes=(
            regimes_with_unseen_targets(baselines)
            if baselines is not None
            else None
        ),
    )

    lines += matched_section(all_runs)

    lines += [
        "",
        "## Nasıl okunur / How to read this",
        "",
        "Raporun ilk hâli, M0'ın tabanı geçmesini beklenen sonuç, geçmemesini",
        "\"daha ilginç\" olan sonuç diye yazıyordu. **Daha ilginç olan sonuç",
        "çıktı — ama yalnızca tek bir rejimde.**",
        "",
        "**Hedefin görüldüğü her yerde M0 tabanı eziyor.** R1'de 0,32, R2'de",
        "0,19, R4'ün beş ailesinde 0,32–0,37 RMSE fark, beş tohumun beşinde.",
        "Özellikler gerçekten bilgi taşıyor ve boru hattı çalışıyor.",
        "",
        "**Hedefin görülmediği tek rejimde M0 tabanın altında.** R3'te eşleşmiş",
        "fark +0,022 ve M0 beş tohumun yalnızca birinde kazanıyor — yani kayıp",
        "küçük ama gürültü değil, tekrarlanabilir. 10.068 özellik ve gradyan",
        "artırma, eğitimde görülmemiş bir proteinde \"ne tahmin edeceğini",
        "bilmeyip ortalamayı söyle\" tabanının gerisinde kalıyor.",
        "",
        "**Ama kayıp sıralamadan değil, seviyeden geliyor.** Kalibrasyon",
        "tablosu R3'te şunu söylüyor: M0'ın kayması **+0,328** — yani M0",
        "görülmemiş hedeflerin bağlanma gücünü sistematik olarak **0,33 log",
        "birim eksik** tahmin ediyor. Ortalaması düzeltildiğinde M0 1,285'e",
        "iniyor ve B1'in 1,303'ünü **geçiyor**; doğrusal kalibrasyonla 1,272,",
        "dört modelin en iyisi. Eğim 0,654, yani tahminler aynı zamanda fazla",
        "sıkışık. Ham RMSE kaybının tamamı bu kaymadan.",
        "",
        "Karşılaştırma için B3 (yalnız protein, `09_baselines.md`): ham 1,583,",
        "kalibre **1,300**, eğim **0,050**. Kâhin, B3'ün tahminlerini neredeyse",
        "düz bir çizgiye indiriyor ve geri kalan hata B1'in sabit tahmininden",
        "ayırt edilemiyor — yani B3'te düzeltilecek bir seviye hatası değil,",
        "düzeltilecek bir şey yok. M0'da var. B2 (yalnız ligand) ikisinin",
        "arasında: kalibre 1,281, eğim 0,458.",
        "",
        "Bu ayrım ürünün iddiası açısından kritik: çıktı sıralı bir liste, yani",
        "seviyeyi kaçırmak atlatılabilir, sıralamayı kaçırmak atlatılamaz.",
        "**Uyarı:** kayma kâhinden geliyor, bir çözüm değil — kurulabilir bir",
        "model bu sayıyı bilmez. Söylediği şey, sorunun ele alınabilir bir",
        "alan kayması olduğu, temsilin bilgisiz olduğu değil.",
        "",
        "`fark` ile `eşleşmiş B1` kolonlarının her satırda aynı çıkması tesadüf",
        "değil: B1 on üç rejimin on üçünde de en iyi taban. Ek bilgi",
        "parantezdeki tohum sayımında.",
        "",
        "R4 satırları hakkında `09_baselines.md`'deki uyarı burada da geçerli:",
        "R4'ün doğrulama kümesi eğitim ailelerinden geliyor, yani bu satırlar",
        "aile içi performans; aile dışı zorluk test kümesi açıldığında görünecek.",
        "Kalibrasyon tablosunda R4 satırı yok, sebebi aynı: o rejimlerin",
        "doğrulama hedeflerinin hepsi eğitimde görülmüş, yani ayrıştırılacak bir",
        "seviye kayması yok (ölçüldüğünde kayma ~0, eğim ~1,15 çıkıyor).",
        "Test kümesi açıldığında satırlar kendiliğinden görünecek.",
        "",
        "M0 beats the floor comfortably wherever the target was seen in training",
        "and loses to it, consistently across seeds, in the one regime where the",
        "target was not. Its R3 correlation is nonzero, unlike the protein-only",
        "baseline's, so the ranking carries signal that the absolute level does",
        "not -- which is the distinction that matters for a ranked-list product.",
    ]

    out = config.path("tables") / "10_m0.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regimes", nargs="*")
    parser.add_argument("--seeds", type=int, nargs="*")
    parser.add_argument("--test", action="store_true")
    parser.add_argument(
        "--unlock-test-set-i-mean-it", action="store_true", dest="unlock"
    )
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()

    if args.test and not args.unlock:
        raise SystemExit(
            "Refusing to open the test set. `training.test_set_locked` says it "
            "is opened once, when every model and regime is ready."
        )
    fold = "test" if args.test else "val"

    config = load_config()
    interim = config.path("interim")
    runs_path = runs_file(interim, "m0", fold)
    baselines_path = runs_file(interim, "baseline", fold)
    baselines = (
        pd.read_parquet(baselines_path) if baselines_path.exists() else None
    )

    if args.report_only:
        if not runs_path.exists():
            raise SystemExit(f"{runs_path} missing; run without --report-only first")
        out = write_report(pd.read_parquet(runs_path), baselines, config)
        print(f"Report rewritten -> {out.relative_to(REPO_ROOT)}")
        return 0

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    y = data["pchembl"].to_numpy(np.float64)

    print("Building the design matrix")
    started = time.perf_counter()
    design = build_design_matrix(config, data)
    X, n_protein, n_molecule = (
        design.X,
        design.protein.shape[1],
        design.fingerprints.shape[1],
    )
    print(
        f"  {X.shape[0]:,} x {X.shape[1]:,}  ({n_molecule:,} molecule + "
        f"{n_protein:,} protein)  nnz {X.nnz / 1e6:.0f}M  "
        f"{X.data.nbytes / 1e6:.0f} MB data  {time.perf_counter() - started:.0f}s"
    )

    splits = discover_splits(config.path("splits"), args.regimes, args.seeds)
    if not splits:
        raise SystemExit("no split files matched")
    settings = config["models"]["m0_classical"]
    params = dict(settings["params"])
    head = config["models"]["m1_frozen_lm"]["head"]
    families = data["family"].to_numpy()
    print(f"\nFitting M0 on {len(splits)} splits, scoring on `{fold}`")

    records = []
    started = time.perf_counter()
    for i, (regime, seed, path) in enumerate(splits, start=1):
        split = pd.read_parquet(path)
        train_rows = split.loc[split["fold"] == "train", "row"].to_numpy(np.int64)
        eval_rows = split.loc[split["fold"] == fold, "row"].to_numpy(np.int64)
        if len(eval_rows) == 0:
            print(f"  {regime} seed {seed}: no `{fold}` rows, skipped")
            continue

        model = fit_gbm(X[train_rows], y[train_rows], params, seed=seed)
        preds = model.predict(X[eval_rows])
        metrics = evaluate(
            y[eval_rows],
            np.asarray(preds),
            include_rmse_variants=True,   # cheap; reporting filters later
            seed=seed,
        )
        records.append(
            {
                "regime": regime,
                "seed": seed,
                "model": "M0",
                "fold": fold,
                "n_train": len(train_rows),
                "n_eval": len(eval_rows),
                **metrics,
            }
        )
        matched_note = ""
        if needs_matched_refit(regime, fold, settings):
            fit_rows, stop_rows, grouping = matched_fit_rows(
                regime, fold, seed, train_rows, families, head
            )
            matched_model = fit_gbm(X[fit_rows], y[fit_rows], params, seed=seed)
            matched_metrics = evaluate(
                y[eval_rows],
                np.asarray(matched_model.predict(X[eval_rows])),
                include_rmse_variants=True,
                seed=seed,
            )
            stop_family = (
                str(families[stop_rows[0]]) if grouping == "family" else None
            )
            records.append(
                {
                    "regime": regime,
                    "seed": seed,
                    "model": "M0_matched",
                    "fold": fold,
                    "inner_grouping": grouping,
                    "stop_family": stop_family,
                    "n_train": len(fit_rows),
                    "n_stop": len(stop_rows),
                    "n_eval": len(eval_rows),
                    **matched_metrics,
                }
            )
            matched_note = (
                f"  matched {matched_metrics['rmse']:.3f} "
                f"(stop {stop_family}, {len(stop_rows) / len(train_rows):.0%})"
            )
        elapsed = time.perf_counter() - started
        print(
            f"  {i}/{len(splits)}  {regime} seed {seed}  "
            f"rmse {metrics['rmse']:.3f}{matched_note}  "
            f"({elapsed / 60:.1f} min, ~{elapsed / i * (len(splits) - i) / 60:.0f} left)",
            flush=True,
        )

    runs = merge_runs(runs_path, pd.DataFrame(records), ("regime", "seed", "model"))
    runs.to_parquet(runs_path, index=False)
    out = write_report(runs, baselines, config)

    print("\n  M0 vs the best baseline (mean RMSE over seeds):")
    plain = runs[runs["model"] == "M0"]
    for regime in sorted(plain["regime"].unique()):
        m0 = plain.loc[plain["regime"] == regime, "rmse"].mean()
        if baselines is None:
            print(f"    {regime:<24} {m0:.3f}")
            continue
        floor = (
            baselines[baselines["regime"] == regime]
            .groupby("baseline")["rmse"]
            .mean()
            .min()
        )
        print(
            f"    {regime:<24} M0 {m0:.3f}  taban {floor:.3f}  "
            f"fark {m0 - floor:+.3f}"
        )

    print(f"\nRuns:   {runs_path.relative_to(REPO_ROOT)}")
    print(f"Report: {out.relative_to(REPO_ROOT)}")
    print("\nNext: M1 (frozen embeddings + shallow head)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
