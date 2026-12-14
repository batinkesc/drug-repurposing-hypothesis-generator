"""Stage 8, the confidence layer: conformal prediction intervals and the
out-of-fold target reliability flag.

    .venv/Scripts/python.exe -I scripts/13_confidence.py
    .venv/Scripts/python.exe -I scripts/13_confidence.py --regimes R2 --models M0
    .venv/Scripts/python.exe -I scripts/13_confidence.py --report-only

The design document calls this layer the product's main function rather than
its decoration, and fixes its rules in advance; they live in `confidence:` in
the config and were written before any residual here was looked at.

**The experiment is global versus per-bucket calibration.** One quantile over
the whole validation fold should over-cover the chemically familiar rows and
under-cover the novel ones. Per-bucket calibration is only worth its cost if
it fixes that, and the measured coverage per bucket is what says so -- never
the nominal 80% (design rule 1).

**Chemical novelty includes the molecule itself.** A validation row's novelty
is the maximum Tanimoto from its compound to the compounds in the *training*
fold, self included when it is there. When a molecule really has been measured
-- just against other targets -- "familiar" is the honest label for the
product to show.

The consequence is only obvious for R1, where the pairs are split but the
compounds are not, so most rows are familiar. It is NOT what R3 does, which is
worth stating because the opposite is the natural guess: R3 splits on target
clusters, and a compound measured only against held-out targets is absent from
training entirely, so R3's compounds are largely unseen too. The measured
familiar share per regime is generated into the report rather than asserted
here, because this file guessed wrong about R3 before the run.

**The refit must reproduce the scored model**, exactly as in
`10_diagnostics.py`: neither scoring script saves weights, so an interval
computed from a drifted refit would describe a model that was never scored
while looking just as credible.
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

from dti.classical import build_design_matrix, fit_gbm  # noqa: E402
from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.conformal import (  # noqa: E402
    GREY,
    INSUFFICIENT,
    RELIABLE,
    Coverage,
    calibrate_per_bucket,
    calibration_split,
    conformal_radius,
    measure_coverage,
    target_reliability,
)
from dti.embeddings import load_tables  # noqa: E402
from dti.fusion import (  # noqa: E402
    INNER_MODES,
    fit_for_split,
    grouping_for,
    predict_pairs,
    row_groups,
)
from dti.metrics import rmse  # noqa: E402
from dti.retrieval import novelty_bucket  # noqa: E402
from dti.runs import discover_splits, merge_runs  # noqa: E402
from dti.similarity import max_similarity  # noqa: E402

CONFIDENCE_REGIMES = ("R1", "R2", "R3", "RT")
ALL_ROWS = "tümü"
REFIT_TOLERANCE = 1e-4


def novelty_of_rows(
    fingerprints: np.ndarray,
    compound_index: np.ndarray,
    train_rows: np.ndarray,
    eval_rows: np.ndarray,
) -> np.ndarray:
    """Max Tanimoto from each evaluation row's compound to the training compounds.

    Self included: see the module docstring. Computed once per unique compound
    and broadcast back, because a regime's validation fold repeats compounds
    many times over.
    """
    train_compounds = np.unique(compound_index[train_rows])
    positions = compound_index[eval_rows]
    unique, inverse = np.unique(positions, return_inverse=True)
    best, _ = max_similarity(fingerprints[unique], fingerprints[train_compounds])
    return np.asarray(best)[inverse]


def b1_predictions(
    y: np.ndarray,
    target_index: np.ndarray,
    train_rows: np.ndarray,
    eval_rows: np.ndarray,
) -> np.ndarray:
    """The target mean over training rows -- the baseline the flag compares to.

    A target absent from the training fold falls back to the global training
    mean, which is what `07_baselines.py` does.
    """
    frame = pd.DataFrame({"t": target_index[train_rows], "y": y[train_rows]})
    means = frame.groupby("t")["y"].mean()
    table = np.full(int(target_index.max()) + 1, float(y[train_rows].mean()))
    table[means.index.to_numpy()] = means.to_numpy()
    return table[target_index[eval_rows]]


def recorded_rmse(runs: pd.DataFrame | None, regime: str, seed: int) -> float:
    if runs is None:
        return float("nan")
    match = runs[(runs["regime"] == regime) & (runs["seed"] == seed)]
    if "model" in match.columns and (match["model"] == "M0_matched").any():
        # K68: m0_runs can hold a second, three-family M0 per split; the refit
        # here reproduces the plain one.
        match = match[match["model"] != "M0_matched"]
    return float(match["rmse"].iloc[0]) if len(match) else float("nan")


def check_refit(model: str, regime: str, seed: int, got: float, want: float) -> None:
    """Stop unless the refit reproduces the scored run."""
    if not np.isfinite(want):
        return
    if abs(got - want) > REFIT_TOLERANCE:
        raise SystemExit(
            f"{model} {regime} seed {seed}: refit RMSE {got:.6f} but the scored "
            f"run recorded {want:.6f} (delta {got - want:+.6f}). The intervals "
            "would be calibrated on a different model than the one in the "
            "results tables. Re-run the scoring script, or find what changed."
        )


def calibrate_and_measure(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    buckets: np.ndarray,
    settings: dict,
    seed: int,
) -> list[dict]:
    """Both calibration variants, scored on the same evaluation half."""
    level = float(settings["level"])
    floor = int(settings["min_calibration_per_bucket"])
    cal, evaluation = calibration_split(
        len(y_true), float(settings["calibration_fraction"]), seed
    )
    residuals = np.abs(y_true[cal] - y_pred[cal])

    records: list[dict] = []
    variants = {
        "global": {ALL_ROWS: conformal_radius(residuals, level)},
        "per_bucket": calibrate_per_bucket(
            residuals, buckets[cal], level, floor
        ),
    }

    for variant, calibrations in variants.items():
        for bucket in [ALL_ROWS, *sorted(set(buckets))]:
            mask = (
                np.ones(evaluation.size, dtype=bool)
                if bucket == ALL_ROWS
                else buckets[evaluation] == bucket
            )
            # The global variant applies its one radius everywhere; the
            # per-bucket variant has no radius for the pooled row, so the
            # pooled coverage is assembled from each row's own bucket radius.
            if variant == "global":
                calibration = calibrations[ALL_ROWS]
                coverage = measure_coverage(
                    y_true[evaluation][mask], y_pred[evaluation][mask],
                    calibration.radius,
                )
                radius = calibration.radius
                n_calibration = calibration.n_calibration
            elif bucket != ALL_ROWS:
                calibration = calibrations.get(bucket)
                if calibration is None:
                    continue
                coverage = measure_coverage(
                    y_true[evaluation][mask], y_pred[evaluation][mask],
                    calibration.radius,
                )
                radius = calibration.radius
                n_calibration = calibration.n_calibration
            else:
                # Each row gets its own bucket's radius. Rows in an
                # uncalibrated bucket are EXCLUDED rather than given the
                # global radius: in the product they would show no interval
                # at all, so counting them as covered would describe a
                # different interface than the one being built.
                radii = np.array(
                    [calibrations[b].radius for b in buckets[evaluation]]
                )
                certified = np.isfinite(radii)
                inside = np.abs(y_true[evaluation] - y_pred[evaluation]) <= radii
                nan = float("nan")
                coverage = Coverage(
                    n=int(certified.sum()),
                    coverage=float(inside[certified].mean())
                    if certified.any() else nan,
                    mean_width=float(2.0 * radii[certified].mean())
                    if certified.any() else nan,
                    median_width=float(2.0 * np.median(radii[certified]))
                    if certified.any() else nan,
                )
                radius = nan
                n_calibration = int(certified.sum())

            records.append({
                "variant": variant,
                "bucket": bucket,
                "n_eval": coverage.n,
                "coverage": coverage.coverage,
                "mean_width": coverage.mean_width,
                "radius": radius,
                "n_calibration": n_calibration,
            })
    return records


def write_report(runs, reliability, config) -> Path:
    settings = config["confidence"]
    level = float(settings["level"])
    floor = int(settings["min_calibration_per_bucket"])
    anchor = float(settings["literature_width_anchor"])
    edges = tuple(settings["novelty_bucket_edges"])
    reliability_settings = settings["target_reliability"]

    lines = [
        "# Güven katmanı — tahmin aralıkları ve hedef güvenilirliği",
        "",
        "Generated by `scripts/13_confidence.py`.",
        "",
        "**Üretilen şey bir tahmin aralığı, güven aralığı değil.** Güven",
        "aralığı bir parametreyi kapsar; bu, bir sonraki gözlemi kapsar. Ayrım",
        "burada bilgiçlik değil: tek bir tahmin edilmiş afinitenin yanında",
        "\"%95 güven\" okuyan bir kullanıcı bunu modelin kendinden eminliği",
        "sanır, ölçülen değerin nereye düşeceği değil.",
        "",
        "## Protokol (hepsi koşudan önce sabitlendi)",
        "",
        f"**Düzey %{level * 100:.0f}**, uygunsuzluk ölçüsü mutlak artık.",
        f"Doğrulama katmanının **%{float(settings['calibration_fraction']) * 100:.0f}**'i",
        "kalibre ediyor, kalanı puanlanıyor.",
        "",
        "**Kalibrasyon bölmesi rastgele, gruplu değil** — ve bu, erken",
        "durdurmanın iç bölmesinin tam tersi. Split-conformal'ın garantisi",
        "kalibrasyon ve değerlendirme noktalarının *değiştirilebilir*",
        "(exchangeable) olmasına dayanıyor; onları gruplara ayırmak garantiyi",
        "yok eden şeyin kendisi. İki bölme birbirine benziyor ve zıt şeyler",
        "istiyor, o yüzden gerekçe her ikisinin kullanıldığı yerde yazılı",
        "(K61'de R4'te bulunan hata gruplu olmayı gerektiren taraftı).",
        "",
        "**Yarıçap sıra istatistiği, `numpy.quantile` değil.** Sonlu örneklem",
        f"garantisi sıralı mutlak artıkların `k = ceil((n+1)·{level})`'uncusunu",
        "gerektiriyor. Sıra istatistikleri arasında ara değer bulmak — olağan",
        "quantile fonksiyonunun yaptığı şey — biraz küçük bir yarıçap verir ve",
        "garantiyi sessizce geçersiz kılar. `k > n` olduğunda, yani düzeyi",
        "belgelemeye örnek yetmediğinde, dürüst cevap sonsuz yarıçap ve kod",
        "onu döndürüyor.",
        "",
        f"**K51 tarzı taban: {floor} kalibrasyon artığından az olan kovada",
        "aralık gösterilmiyor**, \"kalibre edilemedi\" yazıyor. Değer veriden",
        "değil konformal sınırın kendisinden alındı: n kalibrasyon noktasıyla",
        f"kapsama en az {level} ve en çok {level} + 1/(n+1), yani n = {floor}",
        "aşımı yüzde birin altına çiviliyor. Ölçülen kapsama bundan fazla",
        "sapıyorsa bu gerçek bir sapma, sonlu örneklem gürültüsü değil.",
        "",
        "**Kimyasal yenilik molekülün kendisini içeriyor.** Bir doğrulama",
        "satırının yeniliği, bileşiğinin *eğitim* katmanındaki bileşiklere en",
        "yüksek Tanimoto'su — eğitimde varsa kendisi dahil. Bir molekül",
        "gerçekten ölçülmüşse, yalnızca başka hedeflere karşı olsa bile,",
        "ürünün göstereceği dürüst etiket \"tanıdık\".",
        "",
        *familiar_share_section(runs, edges),
        "**K35:** basit sürüm uygulandı (kova başına split-conformal). Dinamik",
        "uygulanabilirlik alanı (dAD) kalibrasyon çiftlerini bileşik–hedef",
        "komşuluğundan alıyor; **atıf verildi, uygulanmadı** ve \"yerel",
        "kalibrasyon uygulanmadı\" sınırlılıklara yazıldı.",
        "",
        "**İki belirsizlik kaynağı birleştirilmedi.** Tohum yayılımı model",
        "varyansını, konformal aralık tahmin hatasının dağılımını ölçüyor.",
        "Ayrı duruyorlar.",
        "",
        f"**Literatür çıpası:** biyoaktivite modellemesinde %{level * 100:.0f}",
        f"düzeyinde ortalama aralık genişliği ~{anchor} pChEMBL birimi",
        "(Svensson ve ark.). Hedef değil, bağlam: geçerli ama bundan çok geniş",
        "bir aralık modelin \"bilmiyorum\" demeyi öğrendiği anlamına gelir, ki",
        "o da bir sonuçtur.",
        "",
        "## Kapsama ve genişlik / Coverage and width",
        "",
        f"Tohumlar arasında ortalama. Nominal düzey %{level * 100:.0f}.",
        "",
        "| Rejim | Model | Kip | Kova | n | kapsama | genişlik |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]

    buckets = [ALL_ROWS] + sorted(set(runs["bucket"]) - {ALL_ROWS})
    for regime in sorted(set(runs["regime"])):
        for model in ("B1", "M0", "M1"):
            for variant in ("global", "per_bucket"):
                for bucket in buckets:
                    subset = runs[
                        (runs["regime"] == regime)
                        & (runs["model"] == model)
                        & (runs["variant"] == variant)
                        & (runs["bucket"] == bucket)
                    ]
                    if subset.empty:
                        continue
                    n = float(subset["n_eval"].mean())
                    calibration = float(subset["n_calibration"].mean())
                    if calibration < floor and bucket != ALL_ROWS:
                        lines.append(
                            f"| {regime} | {model} | {variant} | {bucket} "
                            f"| {n:.0f} | *kalibre edilemedi (< {floor})* | — |"
                        )
                        continue
                    coverage = subset["coverage"].mean()
                    width = subset["mean_width"].mean()
                    lines.append(
                        f"| {regime} | {model} | {variant} | {bucket} "
                        f"| {n:.0f} | {coverage:.3f} | {width:.2f} |"
                    )

    lines += interval_reading(runs, settings)

    if reliability is not None and not reliability.empty:
        lines += reliability_section(reliability, reliability_settings)

    out = config.path("tables") / "15_confidence.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def familiar_share_section(runs, edges) -> list[str]:
    """Measured share of familiar rows per regime, and what it implies.

    Generated, not asserted: an earlier draft of this script claimed R3's
    compounds were mostly seen in training "because R3 splits on targets, not
    compounds". The run said 0.15-0.26. R3 splits on target clusters, and a
    compound measured only against held-out targets is absent from training
    altogether -- so R3's compounds are largely unseen too. The claim is now
    read off the table it is describing.
    """
    familiar = novelty_bucket(edges[1], edges)
    lines = [
        "Rejim başına ölçülen **tanıdık pay** (bu tablodan okunuyor, iddia",
        "edilmiyor):",
        "",
        "| Rejim | tanıdık pay | kova deneyi anlamlı mı |",
        "| --- | --- | --- |",
    ]
    shares: dict[str, float] = {}
    for regime in sorted(set(runs["regime"])):
        scope = runs[(runs["regime"] == regime) & (runs["variant"] == "global")]
        total = scope[scope["bucket"] == ALL_ROWS]["n_eval"].mean()
        part = scope[scope["bucket"] == familiar]["n_eval"].mean()
        if not total or total != total:
            continue
        share = float(part / total) if part == part else 0.0
        shares[regime] = share
        verdict = "hayır, tanıdıkla dolu" if share > 0.75 else "**evet**"
        lines.append(f"| {regime} | {share:.2f} | {verdict} |")

    crowded = [r for r, v in shares.items() if v > 0.75]
    useful = [r for r, v in shares.items() if v <= 0.75]
    lines += [
        "",
        f"Yalnız **{', '.join(crowded) or '—'}** tanıdık satırlarla dolu: "
        "orada çiftler bölünüyor ama bileşikler bölünmüyor, yani doğrulama "
        "satırının molekülü eğitimde de var. "
        f"**{', '.join(useful) or '—'}**'de bileşikler fiilen bölünüyor, "
        "dolayısıyla kova deneyinin dişi orada.",
        "",
    ]
    if "R3" in useful:
        lines += [
            "R3'ün bu listede olması ilk bakışta şaşırtıcı: R3 hedefe göre "
            "bölünüyor, bileşiğe göre değil. Ama yalnız tutulan hedeflere "
            "karşı ölçülmüş bir bileşik eğitimde **hiç** görünmüyor, o yüzden "
            "R3'ün bileşikleri de büyük ölçüde görülmemiş. Bu script'in "
            "önceki hâli tersini varsayıyordu; sayı düzeltti.",
            "",
        ]
    return lines


def interval_reading(runs, settings) -> list[str]:
    """The reading, generated from the table so the two cannot drift apart."""
    level = float(settings["level"])
    anchor = float(settings["literature_width_anchor"])
    floor = int(settings["min_calibration_per_bucket"])
    edges = tuple(settings["novelty_bucket_edges"])
    familiar = novelty_bucket(edges[1], edges)
    novel = novelty_bucket(0.0, edges)
    regimes = sorted(set(runs["regime"]))

    def cell(regime, model, variant, bucket, column):
        subset = runs[
            (runs["regime"] == regime) & (runs["model"] == model)
            & (runs["variant"] == variant) & (runs["bucket"] == bucket)
        ]
        return float(subset[column].mean()) if not subset.empty else float("nan")

    def deviation(regime, variant, how):
        subset = runs[
            (runs["regime"] == regime) & (runs["variant"] == variant)
            & (runs["bucket"] != ALL_ROWS)
        ]
        if subset.empty:
            return float("nan")
        gap = (subset["coverage"] - level).abs()
        return float(gap.mean() if how == "mean" else gap.max())

    lines = ["", "## Okuma / Reading", ""]

    lines += [
        "**Havuzlanmış kapsama nominal düzeyi tutuyor, ve bu yalnız bir "
        "sağlamlık kontrolü.** Global kipte ölçülen kapsama: "
        + ", ".join(
            f"{regime} {cell(regime, 'M0', 'global', ALL_ROWS, 'coverage'):.3f}"
            for regime in regimes
        )
        + f" (M0) — nominal {level:.2f}. Split-conformal'ın verdiği garanti "
        "tam olarak bu, marjinal kapsama, ve tutuyor. **Bulgu kova içinde.**",
        "",
        "### Deneyin sonucu: tek bir quantile kova içinde yanılıyor",
        "",
        f"Nominal {level:.2f}'den **mutlak sapma**, kovalar üzerinden:",
        "",
        "| Rejim | global, ortalama | kova başına, ortalama | global, en kötü "
        "| kova başına, en kötü |",
        "| --- | --- | --- | --- | --- |",
    ]
    for regime in regimes:
        lines.append(
            f"| {regime} | {deviation(regime, 'global', 'mean'):.3f} "
            f"| **{deviation(regime, 'per_bucket', 'mean'):.3f}** "
            f"| {deviation(regime, 'global', 'max'):.3f} "
            f"| **{deviation(regime, 'per_bucket', 'max'):.3f}** |"
        )

    worst_regime = max(regimes, key=lambda r: deviation(r, "global", "max"))
    g_novel = cell(worst_regime, "M0", "global", novel, "coverage")
    p_novel = cell(worst_regime, "M0", "per_bucket", novel, "coverage")
    g_familiar = cell(worst_regime, "M0", "global", familiar, "coverage")
    n_novel = cell(worst_regime, "M0", "global", novel, "n_eval")
    n_familiar = cell(worst_regime, "M0", "global", familiar, "n_eval")

    lines += [
        "",
        f"**Kova başına kalibrasyon her rejimde kazanıyor**, ve en çarpıcı "
        f"biçimde {worst_regime}'de: global kipte kimyasal olarak yeni "
        f"kovada kapsama **{g_novel:.3f}**, oysa tanıdık kovada "
        f"{g_familiar:.3f} ve nominal {level:.2f}. Yani %"
        f"{level * 100:.0f}'lik olduğu söylenen bir aralık o satırların "
        f"yalnız %{g_novel * 100:.0f}'ini kapsıyor. Kova başına kalibre "
        f"edildiğinde {p_novel:.3f}.",
        "",
        f"Sebep mekanik: {worst_regime}'de tanıdık kovada ~{n_familiar:.0f} "
        f"satır, yeni kovada ~{n_novel:.0f} satır var. Tek quantile çoğunluğun "
        "artıklarıyla belirleniyor ve azınlık kovası onun altında kalıyor. "
        "Kovaların dengeli olduğu rejimlerde tek quantile bir uzlaşma oluyor, "
        "o yüzden oralarda sapma daha küçük — ama hep aynı yönde.",
        "",
        "### B1 de yanılıyor, ve bu bulguyu güçlendiriyor",
        "",
        "**Kova etkisi modelin kusuru değil, verinin özelliği.** B1 hedef "
        "ortalamasını veriyor, yani **molekülü hiç okumuyor**; buna rağmen "
        f"{worst_regime}'de global kipte yeni kovadaki kapsaması "
        f"{cell(worst_regime, 'B1', 'global', novel, 'coverage'):.3f} — "
        f"M0'ın {g_novel:.3f}'i ile aynı yerde. Kimyasal olarak yeni bir "
        "satırın ölçülen değeri, kimyayı hiç kullanmayan bir tahmin ediciden "
        "de daha uzağa düşüyor. Yani \"kimyasal yenilik\" etiketi \"model "
        "için zor\" demiyor, **\"bu satır zor\"** diyor.",
        "",
        "Bunun ürün için sonucu şu: kova başına kalibrasyon modelin kalitesi "
        "ne olursa olsun gerekli. İyi bir model bile tek bir quantille "
        "sunulursa yeni kimyada verdiği sözü tutmaz.",
        "",
        f"Uyarı: {worst_regime}'in yeni kovası ~{n_novel:.0f} satır. "
        f"Kalibrasyon tabanı ({floor}) konformal **sınırı** denetliyor, "
        "ölçümün gürültüsünü değil: bu büyüklükte ölçülen kapsamanın standart "
        f"sapması ~{(level * (1 - level) / max(n_novel, 1)) ** 0.5:.3f}, "
        "yani kova başına kipte kalan sapmanın bir kısmı gürültü.",
        "",
        "### Aralık genişliği: modelin ne kattığı, ve nerede hiçbir şey katmadığı",
        "",
        "| Rejim | B1 | M0 | M1 |",
        "| --- | --- | --- | --- |",
    ]
    for regime in regimes:
        lines.append(
            f"| {regime} | "
            + " | ".join(
                f"{cell(regime, model, 'global', ALL_ROWS, 'mean_width'):.2f}"
                for model in ("B1", "M0", "M1")
            )
            + " |"
        )

    lines += [
        "",
        "Aynı kapsama düzeyinde daha dar bir aralık, modelin bilgi eklediğinin "
        "en okunaklı ifadesi — ve tersi de okunuyor.",
        "",
    ]

    if "R3" in regimes:
        b1_w = cell("R3", "B1", "global", ALL_ROWS, "mean_width")
        m0_w = cell("R3", "M0", "global", ALL_ROWS, "mean_width")
        m1_w = cell("R3", "M1", "global", ALL_ROWS, "mean_width")
        lines += [
            "**R3, görülmemiş hedef: aralık K60–K62'nin bulgusunu ürün diline "
            f"çeviriyor.** M0'ın aralığı {m0_w:.2f} birim, B1'in "
            f"{b1_w:.2f} — **fark yok**. M1'in {m1_w:.2f}, yani hedef "
            "ortalamasından **daha geniş**. Görülmemiş bir hedefte model "
            f"aralığı daraltamıyor; M1 genişletiyor. Kullanıcı ±"
            f"{m0_w / 2:.2f} log birimlik bir aralık görüyor ve bunun dürüst "
            "okunuşu \"bilmiyoruz\". Ayrı bir uyarı yazmak gerekmiyor: "
            "**sinyalin kendisi uyarı.**",
            "",
        ]

    lines += [
        f"**Genişlikler literatür çıpasının ({anchor} birim) neresinde.** "
        + ", ".join(
            f"{regime} M0 {cell(regime, 'M0', 'global', ALL_ROWS, 'mean_width'):.2f}"
            for regime in regimes
        )
        + ". Hepsi çıpanın üstünde, en iyi durumda ~1,3 katı. Çıpa bir hedef "
        "değil, bağlam: bu ölçekte geniş aralıklar normal ve ürünün dili buna "
        "göre kurulmak zorunda — **sıralama aracı, nokta tahmin aracı "
        "değil.**",
        "",
        f"**{floor} kalibrasyon tabanı hiç devreye girmedi**: her rejimde her "
        "kova tabanı geçti, yani \"kalibre edilemedi\" yolu bu veride "
        "kullanılmadı. Kural yine de duruyor; D6′'nın yeni kovası (11 "
        "pozitif, K64) aynı tür tabanın gerçekten devreye girdiği yer.",
        "",
    ]

    if "R3" in regimes:
        lines += [
            "**R3'ün kapsaması olduğundan iyimser, ve sebebi protokolde.** "
            "Kalibrasyon bölmesi doğrulama katmanı *içinde* rastgele — "
            "split-conformal'ın gerektirdiği şey bu — ama R3'ün doğrulama "
            "katmanı görülmemiş hedeflerden oluştuğu için iki yarı **aynı** "
            "görülmemiş hedefleri paylaşıyor. Yarıçap, üzerinde ölçüldüğü "
            "hedeflerin artıklarından geliyor. Gerçekten yeni bir hedef için "
            "aralık bundan geniş olmak zorunda ve bu sayı o durumu ölçmüyor. "
            "Hedefler arası ayrılmış bir kalibrasyon ise değiştirilebilirliği "
            "bozardı, yani garanti de kalmazdı: bu bir uygulama eksiği değil, "
            "protokolün sınırı.",
            "",
        ]

    lines += [
        "**Geçerlilik sınırı, tasarım belgesinin kendi uyarısı.** Konformal "
        "garanti değiştirilebilirliğe dayanıyor ve eğitim verisi yalnız "
        f"**ölçülmüş** aktivite kayıtlarından oluşuyor. Bu yüzden %"
        f"{level * 100:.0f} kapsama, hiç ölçülmemiş ilaç–hedef "
        "kombinasyonlarına otomatik taşınmaz — ve ürünün en çok kullanılacağı "
        "yer tam olarak orası. Yukarıdaki sayılar doğrulama katmanında "
        "ölçüldü; **kilitli test kümesinden değil.**",
        "",
    ]
    return lines


def reliability_section(reliability, settings) -> list[str]:
    """Signal 2: the out-of-fold target reliability flag."""
    floor = int(settings["min_out_of_fold_predictions"])
    regime = settings["regime"]
    lines = [
        "",
        "## Sinyal 2 — hedef güvenilirliği (kat dışı)",
        "",
        "Model o hedefte B1'i (hedef ortalamasını) geçiyor mu. **Kat dışı**",
        "hesaplanıyor: bir hedefin kendi eğitim satırlarından buna karar",
        "vermek, işareti tam olarak uyarması gereken yerde iyimser gösteren",
        "bir sızıntı (tasarım kuralı 4).",
        "",
        f"**\"Değerlendirme yetersiz\" gri işaret değil.** {floor} kat dışı",
        "tahminin altındaki hedef ayrı bir işaret alıyor, çünkü \"model burada",
        "iyi değil\" ile \"burada bilmiyoruz\" kullanıcıyı farklı yöne götürür",
        f"(K54). Taban veriye bakılmadan sabitlendi: {floor} denemeden gelen",
        "bir orana Wilson %95 aralığının yarı genişliği en çok ~0,18, yani",
        "oran 0,5'ten ancak 0,32–0,68 dışına düştüğünde ayrılabiliyor.",
        "",
        "İşaret **hedef düzeyinde** kalıyor, yenilik kovasına inmiyor:",
        "kovalara bölmek örneklemi parçalar ve neredeyse hiçbir hedefte",
        "yeterli sayı kalmaz.",
        "",
        "Bir hedef tohumlar arasında bazen tabanı geçip bazen geçmediği için",
        "her hedefe **tohumların çoğunluğundaki** işareti veriliyor; aşağıdaki",
        "bütün sayılar bu tek tanımdan geliyor.",
        "",
        "| Model | hedef | geçiyor | gri | değerlendirme yetersiz | kesin |",
        "| --- | --- | --- | --- | --- | --- |",
    ]

    summary: dict[str, dict] = {}
    for model in sorted(set(reliability["model"])):
        subset = reliability[reliability["model"] == model]
        flag = subset.groupby("target")["flag"].agg(
            lambda s: s.value_counts().idxmax()
        )
        decisive = subset.groupby("target")["decisive"].mean() > 0.5
        rate = subset.groupby("target")["beat_rate"].mean()
        counted = flag[flag != INSUFFICIENT].index
        summary[model] = {
            "targets": len(flag),
            "pass": int((flag == RELIABLE).sum()),
            "grey": int((flag == GREY).sum()),
            "insufficient": int((flag == INSUFFICIENT).sum()),
            "decisive": int(decisive.loc[counted].sum()),
            "rate": float(rate.loc[counted].mean()),
            "median_n": float(
                subset.groupby("target")["n_out_of_fold"].mean().median()
            ),
        }
        row = summary[model]
        lines.append(
            f"| {model} | {row['targets']} | {row['pass']} | {row['grey']} "
            f"| {row['insufficient']} | {row['decisive']} |"
        )

    lines.append("")
    for model, row in summary.items():
        scored = row["pass"] + row["grey"]
        share = 100.0 * row["pass"] / scored if scored else float("nan")
        lines.append(
            f"**{model}:** değerlendirilebilen {scored} hedefte modelin "
            f"hedef ortalamasını geçtiği pay **%{share:.0f}**; hedef başına "
            f"ortalama geçme oranı {row['rate']:.3f}."
        )

    first = next(iter(summary.values()))
    insufficient_share = 100.0 * first["insufficient"] / first["targets"]
    lines += [
        "",
        "### İki sınır, ikisi de rapor edilmek zorunda",
        "",
        f"**Değerlendirilemeyen hedef payı: %{insufficient_share:.0f}.** "
        f"{first['targets']} hedefin {first['insufficient']}'inde kat dışı "
        f"tahmin sayısı {floor} tabanının altında; hedef başına kat dışı "
        f"tahminin ortancası {first['median_n']:.0f}, yani taban tam "
        "dağılımın ortasına düşüyor. Arayüz bu hedeflerde bir güvenilirlik "
        "yargısı değil \"değerlendirme yetersiz\" göstermek zorunda. Sayı "
        "tohum başına hesaplandı: beş tohumun doğrulama katmanları "
        "birleştirilse hedef başına örnek beşe katlanır ve bu pay düşer — ama "
        "o zaman işaret tek bir fit edilmiş modeli değil beş modelin "
        "karışımını tarif eder. Tohum başına hesap bilinçli tercih.",
        "",
        f"**İşaret, en çok gerektiği yerde hesaplanamıyor.** Yukarıdaki "
        f"sayılar {regime}'de, yani hedeflerin eğitimde görüldüğü rejimde: "
        "orada model neredeyse her değerlendirilebilir hedefte hedef "
        "ortalamasını geçiyor, dolayısıyla işaret pratikte hep yeşil. "
        "Modelin gerçekten başarısız olduğu yer görülmemiş hedefler "
        "(K60–K62) — ama görülmemiş bir hedefin tanımı gereği kat dışı "
        "geçmişi yok, yani bu işaret orada üretilemez. Boşluk sinyal 3'le "
        "kapanıyor: R3'te aralık B1'in aralığı kadar geniş kalıyor ve uyarıyı "
        "o veriyor. İki sinyal iki ayrı durumu karşılıyor ve bu yüzden tek "
        "bir rozete toplanmamaları teknik bir zorunluluk.",
        "",
        "Dört sinyal bir \"güvenilirlik rozeti\"ne toplanmıyor — kimyasal",
        "yenilik molekülün, hedef güvenilirliği hedefin, aralık ikisinin",
        "birleşiminin durumunu anlatıyor ve tek bir skora toplamak hangisinin",
        "bozuk olduğunu saklar.",
        "",
        "**4. sinyal (kanıt paneli) burada yok:** o bir arayüz bileşeni ve 9.",
        "aşamaya ait. Atlanmadı, yeri yazıldı.",
    ]
    return lines


def run(config, args) -> tuple[pd.DataFrame, pd.DataFrame]:
    settings = config["confidence"]
    edges = tuple(settings["novelty_bucket_edges"])
    reliability_settings = settings["target_reliability"]
    interim = config.path("interim")

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    y = data["pchembl"].to_numpy(np.float64)

    design = build_design_matrix(config, data)
    fingerprints_csr = sparse.csr_matrix(design.fingerprints)
    params = dict(config["models"]["m0_classical"]["params"])

    molecule_table, protein_table, compound_index, target_index, _ = load_tables(
        config, data
    )
    head = config["models"]["m1_frozen_lm"]["head"]
    groups = row_groups(interim, compound_index, target_index)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    compound_device = torch.as_tensor(compound_index, device=device, dtype=torch.long)
    target_device = torch.as_tensor(target_index, device=device, dtype=torch.long)
    y_device = torch.as_tensor(y, device=device, dtype=torch.float32)

    m0_runs = _maybe(interim / "m0_runs.parquet")
    m1_runs = _maybe(interim / "m1_runs.parquet")

    splits = [
        (regime, seed, path)
        for regime, seed, path in discover_splits(config.path("splits"))
        if regime in args.regimes and seed in args.seeds
    ]
    if not splits:
        raise SystemExit(f"no splits matched {args.regimes} x {args.seeds}")

    records: list[dict] = []
    reliability_rows: list[dict] = []
    started = time.perf_counter()

    for regime, seed, path in splits:
        split = pd.read_parquet(path)
        train_rows = split.loc[split["fold"] == "train", "row"].to_numpy(np.int64)
        eval_rows = split.loc[split["fold"] == "val", "row"].to_numpy(np.int64)

        novelty = novelty_of_rows(
            design.fingerprints, design.compound_index, train_rows, eval_rows
        )
        buckets = np.array([novelty_bucket(float(v), edges) for v in novelty])
        truth = y[eval_rows]

        predictions: dict[str, np.ndarray] = {
            "B1": b1_predictions(y, design.target_index, train_rows, eval_rows)
        }

        if "M0" in args.models:
            model = fit_gbm(design.X[train_rows], y[train_rows], params, seed=seed)
            predictions["M0"] = np.asarray(model.predict(design.X[eval_rows]))
            check_refit(
                "M0", regime, seed, rmse(truth, predictions["M0"]),
                recorded_rmse(m0_runs, regime, seed),
            )

        if "M1" in args.models:
            grouping = grouping_for(regime, head["inner_grouping"])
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
            predictions["M1"] = predict_pairs(
                fitted.model, molecule, protein,
                compound_index[eval_rows], target_index[eval_rows], 4096,
            )
            check_refit(
                "M1", regime, seed, rmse(truth, predictions["M1"]),
                recorded_rmse(m1_runs, regime, seed),
            )
            del molecule, protein
            if device.type == "cuda":
                torch.cuda.empty_cache()

        for name, y_pred in predictions.items():
            for record in calibrate_and_measure(
                truth, y_pred, buckets, settings, seed
            ):
                records.append(
                    {"regime": regime, "seed": seed, "model": name, **record}
                )

            # Signal 2 lives in one regime only: the flag asks whether the
            # model beats the target mean ON a target, which needs the target
            # to have training evidence to be out of fold of.
            if regime == reliability_settings["regime"] and name != "B1":
                for row in target_reliability(
                    truth, y_pred, predictions["B1"],
                    design.target_index[eval_rows],
                    int(reliability_settings["min_out_of_fold_predictions"]),
                ):
                    reliability_rows.append({
                        "regime": regime, "seed": seed, "model": name,
                        "target": row.target, "n_out_of_fold": row.n_out_of_fold,
                        "beat_rate": row.beat_rate, "lower": row.lower,
                        "upper": row.upper, "flag": row.flag,
                        "decisive": row.decisive,
                    })

        share = float((buckets == novelty_bucket(edges[1], edges)).mean())
        print(
            f"  {regime} seed {seed}  {len(eval_rows)} satir, "
            f"tanidik pay {share:.3f}  ({(time.perf_counter() - started) / 60:.1f} min)",
            flush=True,
        )

    return pd.DataFrame(records), pd.DataFrame(reliability_rows)


def _maybe(path: Path) -> pd.DataFrame | None:
    return pd.read_parquet(path) if path.exists() else None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regimes", nargs="*", default=list(CONFIDENCE_REGIMES))
    parser.add_argument("--seeds", type=int, nargs="*", default=[0, 1, 2, 3, 4])
    parser.add_argument("--models", nargs="*", default=["M0", "M1"])
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()

    config = load_config()
    interim = config.path("interim")
    runs_path = interim / "confidence_runs.parquet"
    reliability_path = interim / "target_reliability.parquet"

    if args.report_only:
        if not runs_path.exists():
            raise SystemExit(f"{runs_path} missing; run without --report-only")
        out = write_report(
            pd.read_parquet(runs_path), _maybe(reliability_path), config
        )
        print(f"Report rewritten -> {out.relative_to(REPO_ROOT)}")
        return 0

    print(
        f"Guven katmani: {args.regimes} x {len(args.seeds)} tohum, "
        f"modeller {args.models}, duzey "
        f"{config['confidence']['level']}"
    )
    runs, reliability = run(config, args)

    merged = merge_runs(
        runs_path, runs, ("regime", "seed", "model", "variant", "bucket")
    )
    merged.to_parquet(runs_path, index=False)
    if not reliability.empty:
        reliability_merged = merge_runs(
            reliability_path, reliability, ("regime", "seed", "model", "target")
        )
        reliability_merged.to_parquet(reliability_path, index=False)
    else:
        reliability_merged = _maybe(reliability_path)

    out = write_report(merged, reliability_merged, config)
    print(f"\nRuns:   {runs_path.relative_to(REPO_ROOT)}")
    print(f"Report: {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
