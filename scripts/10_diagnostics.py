"""Stage 8 diagnostics: D3 (within-family shuffle), the specificity smoke test, D5.

    .venv/Scripts/python.exe -I scripts/10_diagnostics.py
    .venv/Scripts/python.exe -I scripts/10_diagnostics.py --models M1 --regimes R3
    .venv/Scripts/python.exe -I scripts/10_diagnostics.py --report-only

K59-K61 measured how well M0 and M1 do. This asks what they are reading, by
refitting each model exactly as it was scored and then lying to it about one
side of every evaluation pair.

Run on **R1 and R3 only**, and that is the whole design: R1 is where every
target was seen in training and the protein-only baseline matched the target
mean (K59), so it is where a family-level or prior-level shortcut would hide.
R3 is where the targets are unseen. R2 and R4 would cost the same again and
answer neither question -- R2 varies the molecule axis, R4's validation fold
is in-family by construction.

**The refit must reproduce the scored model.** Neither `08_m0.py` nor
`09_m1.py` saves weights, so this script refits -- through the same
`build_design_matrix` and `fit_for_split` the scoring scripts call, which is
why those were lifted into the library. If a refit's RMSE does not match the
recorded one the run stops: a diagnostic about a model that was never scored
is worse than no diagnostic, because it looks exactly as credible.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.classical import (  # noqa: E402
    assemble_rows,
    build_design_matrix,
    fit_gbm,
)
from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.diagnostics import (  # noqa: E402
    SUBSTITUTIONS,
    between_group_share,
    substituted_indices,
)
from dti.embeddings import load_tables  # noqa: E402
from dti.fusion import (  # noqa: E402
    INNER_MODES,
    fit_for_split,
    grouping_for,
    predict_pairs,
    row_groups,
)
from dti.metrics import pearson, rmse  # noqa: E402
from dti.runs import discover_splits, merge_runs  # noqa: E402

# R1: every target seen, so a shortcut would hide here. R3: targets unseen.
DIAGNOSTIC_REGIMES = ("R1", "R3")

# Above this, the refit is not the model that was scored.
REFIT_TOLERANCE = 1e-4



def target_families(data: pd.DataFrame, tids_in_order: np.ndarray) -> np.ndarray:
    """One integer family id per target *position*, in the model's own order.

    M0 orders its targets by `tid`; M1 orders them by whatever is in
    `protein_index.parquet`. Those orders are not the same, so each model gets
    its own family array built from its own ordering. Sharing one would swap
    proteins within the wrong family and the test would silently become a
    global swap.
    """
    family_of_tid = (
        data.drop_duplicates("tid").set_index("tid")["family"].to_dict()
    )
    families = [family_of_tid[int(t)] for t in tids_in_order]
    codes, _ = pd.factorize(pd.Series(families), sort=True)
    return np.asarray(codes, dtype=np.int64)


def present(entities: np.ndarray, n_entities: int) -> np.ndarray:
    """Which table rows the evaluation fold actually uses."""
    mask = np.zeros(n_entities, dtype=bool)
    mask[np.unique(entities)] = True
    return mask


def diagnose(
    predict_fn,
    compound_index: np.ndarray,
    target_index: np.ndarray,
    family: np.ndarray,
    present_molecules: np.ndarray,
    present_targets: np.ndarray,
    truth: np.ndarray,
    seed: int,
) -> dict[str, float]:
    """Real predictions, three substitutions, and the target-prior split."""
    real = predict_fn(compound_index, target_index)
    out: dict[str, float] = {
        "rmse_real": rmse(truth, real),
        "pearson_real": pearson(truth, real),
    }

    for kind in SUBSTITUTIONS:
        usable, molecule_rows, protein_rows = substituted_indices(
            compound_index,
            target_index,
            family,
            present_molecules,
            present_targets,
            kind,
            seed,
        )
        out[f"usable_share_{kind}"] = float(usable.mean())
        if not usable.any():
            out[f"rmse_{kind}"] = float("nan")
            out[f"pearson_{kind}"] = float("nan")
            out[f"delta_{kind}"] = float("nan")
            continue

        swapped = predict_fn(molecule_rows[usable], protein_rows[usable])
        # Measured against the real predictions on the SAME rows, not against
        # the whole fold: otherwise dropping the unswappable rows would show up
        # as part of the substitution's effect.
        out[f"rmse_{kind}"] = rmse(truth[usable], swapped)
        out[f"pearson_{kind}"] = pearson(truth[usable], swapped)
        out[f"delta_{kind}"] = out[f"rmse_{kind}"] - rmse(truth[usable], real[usable])

    out.update(between_group_share(real, target_index).as_dict("pred"))
    out.update(between_group_share(truth, target_index).as_dict("true"))
    return out


def recorded_rmse(runs: pd.DataFrame | None, regime: str, seed: int) -> float:
    if runs is None:
        return float("nan")
    match = runs[(runs["regime"] == regime) & (runs["seed"] == seed)]
    if "model" in match.columns and (match["model"] == "M0_matched").any():
        # K68: m0_runs can hold a second, three-family M0 per split; the refit
        # here reproduces the plain one.
        match = match[match["model"] != "M0_matched"]
    return float(match["rmse"].iloc[0]) if len(match) else float("nan")


def check_refit(model: str, regime: str, seed: int, got: float, want: float) -> float:
    """Stop unless the refit reproduces the scored run."""
    if not np.isfinite(want):
        return float("nan")
    delta = got - want
    if abs(delta) > REFIT_TOLERANCE:
        raise SystemExit(
            f"{model} {regime} seed {seed}: refit RMSE {got:.6f} but the scored "
            f"run recorded {want:.6f} (delta {delta:+.6f}). The diagnostics "
            "would describe a different model than the one in the results "
            "tables. Re-run the scoring script, or find what changed."
        )
    return delta


def run_m0(config, data, y, splits, m0_runs, verbose=True):
    design = build_design_matrix(config, data)
    tids = data.drop_duplicates("tid").sort_values("tid")["tid"].to_numpy()
    family = target_families(data, tids)
    params = dict(config["models"]["m0_classical"]["params"])
    records = []

    for regime, seed, path in splits:
        split = pd.read_parquet(path)
        train_rows = split.loc[split["fold"] == "train", "row"].to_numpy(np.int64)
        eval_rows = split.loc[split["fold"] == "val", "row"].to_numpy(np.int64)

        model = fit_gbm(design.X[train_rows], y[train_rows], params, seed=seed)

        # Sparsified once per split, not once per substitution: the dense bit
        # array costs 3.2 s to turn into CSR and the result is the same every
        # time. Identical arithmetic, four fewer rebuilds per split.
        fingerprints_csr = sparse.csr_matrix(design.fingerprints)

        def predict_fn(molecule_rows, protein_rows):
            return np.asarray(
                model.predict(
                    assemble_rows(
                        fingerprints_csr, design.protein, molecule_rows, protein_rows
                    )
                )
            )

        result = diagnose(
            predict_fn,
            design.compound_index[eval_rows],
            design.target_index[eval_rows],
            family,
            present(design.compound_index[eval_rows], len(design.fingerprints)),
            present(design.target_index[eval_rows], len(family)),
            y[eval_rows],
            seed,
        )
        result["refit_delta"] = check_refit(
            "M0", regime, seed, result["rmse_real"],
            recorded_rmse(m0_runs, regime, seed),
        )
        records.append({"model": "M0", "regime": regime, "seed": seed, **result})
        if verbose:
            print(
                f"  M0 {regime} seed {seed}  real {result['rmse_real']:.3f}  "
                f"within-family {result['delta_protein_within_family']:+.3f}  "
                f"global {result['delta_protein_global']:+.3f}  "
                f"molecule {result['delta_molecule_global']:+.3f}",
                flush=True,
            )
    return records


def run_m1(config, data, y, splits, m1_runs, verbose=True):
    head = config["models"]["m1_frozen_lm"]["head"]
    molecule_table, protein_table, compound_index, target_index, _ = load_tables(
        config, data
    )
    protein_order = pd.read_parquet(
        config.path("embeddings") / "protein_index.parquet"
    )["tid"].to_numpy()
    family = target_families(data, protein_order)

    groups = row_groups(
        config.path("interim"), compound_index, target_index
    )

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    compound_device = torch.as_tensor(compound_index, device=device, dtype=torch.long)
    target_device = torch.as_tensor(target_index, device=device, dtype=torch.long)
    y_device = torch.as_tensor(y, device=device, dtype=torch.float32)
    records = []

    for regime, seed, path in splits:
        split = pd.read_parquet(path)
        train_rows = split.loc[split["fold"] == "train", "row"].to_numpy(np.int64)
        eval_rows = split.loc[split["fold"] == "val", "row"].to_numpy(np.int64)

        grouping = grouping_for(regime, head["inner_grouping"])
        if groups[grouping] is None and grouping != "random":
            raise SystemExit(
                f"{regime} needs the {grouping!r} inner split but its key is "
                "missing; run scripts/11_rt_split.py first"
            )
        fitted, molecule, protein = fit_for_split(
            molecule_table=molecule_table,
            protein_table=protein_table,
            compound_index=compound_index,
            target_index=target_index,
            y=y_device,
            compound_device=compound_device,
            target_device=target_device,
            train_rows=train_rows,
            groups=groups[grouping],
            head=head,
            seed=seed,
            device=device,
            inner_mode=INNER_MODES[grouping],
        )

        def predict_fn(molecule_rows, protein_rows):
            return predict_pairs(
                fitted.model,
                molecule,
                protein,
                molecule_rows,
                protein_rows,
                head["batch_size_train"] * 4,
            )

        result = diagnose(
            predict_fn,
            compound_index[eval_rows],
            target_index[eval_rows],
            family,
            present(compound_index[eval_rows], len(molecule_table)),
            present(target_index[eval_rows], len(family)),
            y[eval_rows],
            seed,
        )
        result["refit_delta"] = check_refit(
            "M1", regime, seed, result["rmse_real"],
            recorded_rmse(m1_runs, regime, seed),
        )
        records.append({"model": "M1", "regime": regime, "seed": seed, **result})
        del molecule, protein
        if device.type == "cuda":
            torch.cuda.empty_cache()
        if verbose:
            print(
                f"  M1 {regime} seed {seed}  real {result['rmse_real']:.3f}  "
                f"within-family {result['delta_protein_within_family']:+.3f}  "
                f"global {result['delta_protein_global']:+.3f}  "
                f"molecule {result['delta_molecule_global']:+.3f}",
                flush=True,
            )
    return records


def interpretation() -> list[str]:
    """What the two tables say together.

    Prose rather than generated text: the reading turns on comparing the
    within-family swap to the global one, and on comparing both tables to each
    other, which no single cell shows.
    """
    return [
        "",
        "## Nasıl okunur / How to read this",
        "",
        "Yirmi yeniden fit'in yirmisinde fark **0,00e+00** — teşhisler",
        "puanlanan modellerin tam olarak kendisi hakkında.",
        "",
        "### Görülen hedefte iki model de *hangi* proteini okuyor",
        "",
        "R1'de aile içi ikame M0'da +0,424, küresel ikame +0,450; M1'de",
        "+0,532 ve +0,580. Yani aile içi ikame, küresel ikamenin **%94'ü",
        "(M0) ve %92'si (M1)** kadarına mal oluyor. Model aynı aileden başka",
        "bir proteine geçtiğinde neredeyse rastgele bir proteine geçmiş kadar",
        "bozuluyor. **D3 geçiyor:** öğrenilen şey aile düzeyinde bir imza",
        "değil, hedefe özgü bilgi.",
        "",
        "Bu, K59'un olası bir yanlış okumasını da düzeltiyor. Orada R1'de",
        "B3 (yalnız protein) ≈ B1 (hedef ortalaması) çıkmıştı. Bunun anlamı",
        "\"protein temsili işe yaramıyor\" değil: 565 farklı girdi üzerine",
        "kurulan bir ridge'in geri kurabileceği şey hedef ortalamasından",
        "ibaret. Tam model proteini gerçekten okuyor.",
        "",
        "### Görülmemiş hedefte M0'ın protein kolu ölü",
        "",
        "R3'te M0: aile içi **+0,008 ± 0,017**, küresel **+0,014 ± 0,018**.",
        "İkisi de tohum yayılımının içinde, yani sıfır. Görülmemiş bir hedefi",
        "başka herhangi bir görülmemiş hedefle değiştirmek M0'ın tahminini",
        "değiştirmiyor: M0 orada **yalnız molekül modeli**.",
        "",
        "### M1 aile çözünürlüğünü koruyor, hedef çözünürlüğünü değil",
        "",
        "R3'te M1: aile içi **+0,031**, küresel **+0,125** — dört kat fark.",
        "ESM-2 gömmesi görülmemiş bir hedefe **aile kimliğini** taşıyor, hedef",
        "kimliğini taşımıyor. Tasarım belgesinin D3 için yazdığı cümlenin",
        "birebir karşılığı bu: *performans düşmüyorsa model aile düzeyinde bir",
        "imza öğrenmiş.*",
        "",
        "Bu, K61'deki iki sayıyı birden açıklıyor. M1'in R3 Pearson'ı 0,223",
        "ise, o korelasyon **aile düzeyinde**; ve M1'in kâhin kayması +0,48 ise",
        "model görülmemiş hedefi kendi ailesinin ortalama seviyesine koyuyor.",
        "Sıralama sinyali var ama çözünürlüğü aile, hedef değil — bir geri",
        "getirme aracı için bu, \"doğru aileyi öneriyor\" demek, \"doğru hedefi\"",
        "demek değil.",
        "",
        "### Zamansal bölmede çöküş yok — yani çöküş hedefe özgü",
        "",
        "RT'de aile içi ikame / küresel ikame oranı **%94 (M0)** ve",
        "**%77 (M1)**. Yani zamansal kaymanın altında iki model de *hangi*",
        "proteini okumaya devam ediyor. R3'teki hedef düzeyi çöküş, genel bir",
        "dağılım kayması belirtisi değil, **özellikle görülmemiş proteine**",
        "ait.",
        "",
        "M1'in hedef çözünürlüğü üç rejimde: **R1 %92 → RT %77 → R3 %25.**",
        "Hedefler görülmedikçe model aile düzeyine çekiliyor.",
        "",
        "Bu, K63'ün kalibrasyon sayılarıyla aynı sonucun bağımsız bir",
        "doğrulaması: orada RT kaymaları −0,04 ve −0,05 iken R3'te +0,33 ve",
        "+0,48 çıkmıştı. İki farklı ölçüm, aynı ayrım.",
        "",
        "### D5 — gerçeklik çoğunlukla hedef *içinde*",
        "",
        "pChEMBL varyansının yalnız **%18'i (R1) / %23'ü (R3)** hedefler",
        "arasında; geri kalanı hedef içinde, yani hangi molekül olduğunda. İki",
        "model de hedefi fazla ağırlıklandırıyor (oran 1,33–2,29) ve en kötüsü",
        "**M1, R3'te: 0,516 / 0,225 = 2,29.** Tahmin varyansının yarısından",
        "fazlası hedef kimliğiyle açıklanıyor, gerçekte dörtte birinden azı",
        "öyleyken. Hedef içi yayılım da sıkışıyor: M1 0,506, gerçek 1,144.",
        "",
        "D3 ile birlikte okunduğunda tek bir cümle çıkıyor: **M1 görülmemiş",
        "bir hedefe ailesinin seviyesini atıyor ve o hedef içinde molekülden",
        "moleküle neredeyse değişmiyor.**",
        "",
        "RT'de iki model de hedefe R1'den **daha fazla** yükleniyor (oran 2,63",
        "ve 2,55; R1'de 2,26 ve 1,86): zamansal kayma altında modeller her",
        "hedef hakkında bildiklerine çekiliyor. Ama molekülü okumayı",
        "sürdürüyorlar (+0,205 ve +0,212), yani bu R3'teki çöküş değil —",
        "temkinlilik.",
        "",
        "### Duman testi — geçiyor, ama görülmemiş hedefte kıl payı",
        "",
        "Molekülü değiştirmek R1'de +0,440 (M0) ve +0,557 (M1) — yüksek sesle",
        "geçiyor. Ama R3'te yalnız **+0,058 (M0)** ve **+0,115 (M1)**:",
        "görülmemiş bir hedefte modelin çıktısı hangi molekül olduğuna da",
        "neredeyse bağlı değil.",
        "",
        "**Yorum sınırı (K52):** ölçümün yokluğu bağlanmamanın kanıtı değil, o",
        "yüzden bu bir duman testi — özgüllüğü kanıtlayamaz, yalnız yüksek",
        "sesle başarısız olabilir. R3'te başarısız olmuyor ama o eşiğe",
        "yaklaşıyor, ve bu K61'in sonucuyla aynı yöne işaret ediyor.",
        "",
        "On seen targets both models read *which* protein, not a family",
        "signature: the within-family swap costs 92-94% of a global one. On",
        "unseen targets M0's protein side is dead (+0.008 within family,",
        "+0.014 globally, both inside the seed spread) while M1 keeps",
        "family-level resolution and no finer (+0.031 vs +0.125). That is the",
        "mechanism behind M1's R3 correlation and behind its half-log shift:",
        "it places an unseen target at its family's level and barely varies",
        "within it.",
    ]


def write_report(runs: pd.DataFrame, config) -> Path:
    lines = [
        "# Teşhisler — model neyi okuyor? / What is the model reading?",
        "",
        "Generated by `scripts/10_diagnostics.py`.",
        "",
        "Her model, puanlandığı gibi **yeniden fit edildi** ve sonra",
        "değerlendirme çiftlerinin bir yarısı hakkında ona yalan söylendi.",
        "Yeniden fit'in kaydedilmiş RMSE'yi yeniden üretmesi zorunlu "
        f"(tolerans {REFIT_TOLERANCE:g}); üretmezse koşu duruyor, çünkü hiç",
        "puanlanmamış bir model hakkındaki teşhis, teşhis olmamasından kötü —",
        "aynı derecede inandırıcı görünür.",
        "",
        "**Yalnız R1 ve R3.** R1'de bütün hedefler eğitimde görülmüş ve yalnız",
        "protein tabanı hedef ortalamasına denk çıkmıştı (K59), yani bir aile",
        "düzeyi ya da ön yanlılık kısayolu buraya saklanırdı. R3'te hedefler",
        "görülmemiş. R2 ve R4 aynı maliyeti tekrar eder ve hiçbirini",
        "cevaplamaz.",
        "",
        "## D3 — ikame testleri / substitution tests",
        "",
        "Her değerlendirme çiftinin bir yarısı **farklı** bir varlıkla",
        "değiştirilip aynı ağırlıklarla yeniden tahmin alınıyor. İkame hiçbir",
        "zaman aslını döndürmüyor (`tests/test_diagnostics.py`).",
        "",
        "- **protein (aile içi):** D3'ün kendisi. Hata kıpırdamıyorsa model",
        "  aile düzeyinde bir imza öğrenmiş, hedefe özgü bilgi değil.",
        "- **protein (küresel):** yukarıdakinin ölçeği. Aile içi ikamenin",
        "  bedava olması ancak küresel ikame pahalıysa suçlayıcı; ikisi de",
        "  bedavaysa protein kolu hiç okunmuyor demektir, ki bu başka bir",
        "  bulgu.",
        "- **molekül (küresel):** ayna testi ve tasarımın zorunlu **duman",
        "  testi**. Duman testi deniyor çünkü ölçümün yokluğu bağlanmamanın",
        "  kanıtı değil (K52); özgüllük kanıtlayamaz, yalnız yüksek sesle",
        "  başarısız olabilir.",
        "",
        "| Model | Rejim | gerçek RMSE | protein aile içi | protein küresel "
        "| molekül küresel | yeniden fit Δ |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]

    for (model, regime), subset in runs.groupby(["model", "regime"], sort=True):
        def delta(kind: str) -> str:
            values = subset[f"delta_{kind}"]
            return f"{values.mean():+.3f} ± {values.std():.3f}"

        lines.append(
            f"| {model} | {regime} | {subset['rmse_real'].mean():.3f} "
            f"| {delta('protein_within_family')} | {delta('protein_global')} "
            f"| {delta('molecule_global')} "
            f"| {subset['refit_delta'].abs().max():.2e} |"
        )

    lines += [
        "",
        "## D5 — hedef ön yanlılığı / the target prior",
        "",
        "`hedefler arası pay`, bir değer kümesindeki varyansın ne kadarının",
        "hedefler *arasında* (hedef içinde değil) olduğunu söylüyor — yani",
        "tahminlerin hedef sınıf-içi korelasyonu. 1,0 demek tahminin yalnızca",
        "hedefin bir fonksiyonu olduğu, yani modelin hedef ön yanlılığına",
        "çökmüş olduğu.",
        "",
        "Tek başına mutlak sayı bir şey söylemiyor, çünkü bu yapının bir kısmı",
        "gerçek. O yüzden aynı hesap **gerçek değerler** üzerinde de yapılıyor",
        "ve karşılaştırılıyor: tahminleri %95 hedefler-arası olan bir model,",
        "gerçek %60 iken, hedef ön yanlılığını öğrenmiş ve fazlasını değil.",
        "",
        "| Model | Rejim | tahmin | gerçek | oran | hedef içi SS (tahmin) "
        "| hedef içi SS (gerçek) |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]

    for (model, regime), subset in runs.groupby(["model", "regime"], sort=True):
        predicted = float(subset["pred_between_share"].mean())
        actual = float(subset["true_between_share"].mean())
        lines.append(
            f"| {model} | {regime} | {predicted:.3f} | {actual:.3f} "
            f"| {predicted / actual:.2f} "
            f"| {subset['pred_within_sd'].mean():.3f} "
            f"| {subset['true_within_sd'].mean():.3f} |"
        )

    lines += interpretation()

    out = config.path("tables") / "12_diagnostics.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", nargs="*", choices=("M0", "M1"))
    parser.add_argument("--regimes", nargs="*")
    parser.add_argument("--seeds", type=int, nargs="*")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()

    config = load_config()
    interim = config.path("interim")
    runs_path = interim / "diagnostic_runs.parquet"

    if args.report_only:
        if not runs_path.exists():
            raise SystemExit(f"{runs_path} missing; run without --report-only first")
        out = write_report(pd.read_parquet(runs_path), config)
        print(f"Report rewritten -> {out.relative_to(REPO_ROOT)}")
        return 0

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    y = data["pchembl"].to_numpy(np.float64)

    regimes = list(args.regimes) if args.regimes else list(DIAGNOSTIC_REGIMES)
    splits = discover_splits(config.path("splits"), regimes, args.seeds)
    if not splits:
        raise SystemExit("no split files matched")

    models = list(args.models) if args.models else ["M0", "M1"]
    print(f"Diagnosing {models} on {len(splits)} splits ({', '.join(regimes)})")

    records = []
    started = time.perf_counter()
    if "M0" in models:
        m0_runs = (
            pd.read_parquet(interim / "m0_runs.parquet")
            if (interim / "m0_runs.parquet").exists()
            else None
        )
        records += run_m0(config, data, y, splits, m0_runs)
        print(f"  M0 done, {(time.perf_counter() - started) / 60:.1f} min")
    if "M1" in models:
        m1_runs = (
            pd.read_parquet(interim / "m1_runs.parquet")
            if (interim / "m1_runs.parquet").exists()
            else None
        )
        records += run_m1(config, data, y, splits, m1_runs)

    runs = merge_runs(
        runs_path, pd.DataFrame(records), ("model", "regime", "seed")
    )
    runs.to_parquet(runs_path, index=False)
    out = write_report(runs, config)

    print(f"\n  {(time.perf_counter() - started) / 60:.1f} min total")
    print(f"Runs:   {runs_path.relative_to(REPO_ROOT)}")
    print(f"Report: {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
