"""Measurement-type inventory: does Ki/Kd belong in the same model as IC50?

K41 and K55. The filter admits Ki, Kd and IC50 and merges all three onto the
pChEMBL axis, but they do not measure the same thing: Kd is a binding affinity,
Ki an inhibition constant, IC50 the half-maximal inhibitory concentration under
one particular assay setup. Calling the model's output "predicted binding
affinity" is wrong while IC50 is in the data (hence K40), and training on the
mixture is only defensible if the mixture does not introduce a systematic
offset.

The question this script answers is therefore not "how many of each" but:

    For the SAME target-compound pair, is IC50 systematically shifted
    relative to Ki/Kd?

A paired design, because it controls for the pair itself: the ~10k pairs
measured both ways are the only place where the two scales can be compared
without confounding by which compounds and targets happen to be assayed each
way.

DECISION RULE, FIXED BEFORE LOOKING (E3/K31 logic -- a threshold chosen after
seeing the data destroys the claim that it was a test):

    If the median paired difference exceeds MATERIAL_SHIFT log units, the
    mixture carries a systematic offset and a Ki/Kd-only model returns as the
    single ablation. Otherwise one model stands and the mixture is written up
    as a stated limitation.

MATERIAL_SHIFT is 0.5. Reasoning: the within-family pChEMBL standard deviation
is 1.21-1.41 log units, and the cross-family spread of means is 0.72 -- which
was already judged large enough to require three RMSE variants in R4. An
offset of half a log unit is comparable to that, so it is the point at which a
measurement-type effect stops being noise and starts being a confounder.

Input:  data/interim/activities.parquet, compounds_standardised.parquet,
        data/processed/dataset.parquet
Output: reports/tables/08_measurement_inventory.md

Usage::

    python scripts/06b_measurement_inventory.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.config import REPO_ROOT, load_config  # noqa: E402

BINDING_TYPES = ("Ki", "Kd")
FUNCTIONAL_TYPES = ("IC50",)
MATERIAL_SHIFT = 0.5


def load_activity_level(config) -> pd.DataFrame:
    """Per-activity rows restricted to the pairs that reached the dataset."""
    interim = config.path("interim")
    activities = pd.read_parquet(
        interim / "activities.parquet",
        columns=[
            "activity_id",
            "assay_id",
            "molregno",
            "tid",
            "family",
            "standard_type",
            "pchembl_value",
            "assay_description",
        ],
    )
    compounds = pd.read_parquet(
        interim / "compounds_standardised.parquet",
        columns=["molregno", "canonical_smiles"],
    )
    dataset = pd.read_parquet(
        config.path("processed") / "dataset.parquet",
        columns=["tid", "canonical_smiles"],
    )
    merged = activities.merge(compounds, on="molregno", how="inner")
    # Restrict to the modelling pairs: the inventory has to describe the data
    # the model will see, not the raw extract.
    return merged.merge(dataset, on=["tid", "canonical_smiles"], how="inner")


def type_distribution(frame: pd.DataFrame) -> pd.DataFrame:
    table = (
        frame.pivot_table(
            index="family",
            columns="standard_type",
            values="activity_id",
            aggfunc="count",
            fill_value=0,
        )
        .reindex(columns=["Ki", "Kd", "IC50"], fill_value=0)
    )
    table["toplam"] = table.sum(axis=1)
    table["IC50 %"] = (100 * table["IC50"] / table["toplam"]).round(1)
    return table


def paired_shift(frame: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """IC50 minus Ki/Kd, per pair, for pairs measured both ways."""
    frame = frame.copy()
    frame["group"] = np.where(
        frame["standard_type"].isin(BINDING_TYPES), "binding", "functional"
    )
    per_pair = (
        frame.groupby(["tid", "canonical_smiles", "family", "group"])["pchembl_value"]
        .median()
        .unstack("group")
    )
    both = per_pair.dropna(subset=["binding", "functional"]).copy()
    both["difference"] = both["functional"] - both["binding"]

    summary = {
        "n_pairs_both_ways": len(both),
        "median_difference": float(both["difference"].median()),
        "mean_difference": float(both["difference"].mean()),
        "iqr_low": float(both["difference"].quantile(0.25)),
        "iqr_high": float(both["difference"].quantile(0.75)),
        "share_within_half_log": float((both["difference"].abs() <= 0.5).mean()),
    }
    if len(both) > 10:
        result = stats.wilcoxon(both["difference"], zero_method="zsplit")
        summary["wilcoxon_p"] = float(result.pvalue)
    else:
        summary["wilcoxon_p"] = float("nan")

    by_family = (
        both.reset_index()
        .groupby("family")["difference"]
        .agg(["size", "median", "mean", "std"])
        .round(3)
    )
    return by_family, summary


def composition(dataset: pd.DataFrame) -> pd.DataFrame:
    def label(types: str) -> str:
        present = set(types.split("|"))
        has_binding = bool(present & set(BINDING_TYPES))
        has_functional = bool(present & set(FUNCTIONAL_TYPES))
        if has_binding and has_functional:
            return "karışık / mixed"
        return "yalnız Ki/Kd / binding only" if has_binding else "yalnız IC50 / IC50 only"

    frame = dataset.assign(composition=dataset["assay_types"].map(label))
    table = frame.groupby("composition").agg(
        çift=("pchembl", "size"),
        hedef=("tid", "nunique"),
        pChEMBL_ortanca=("pchembl", "median"),
    )
    table["çift %"] = (100 * table["çift"] / len(dataset)).round(1)
    return table.round(3)


def heterogeneity(frame: pd.DataFrame, dataset: pd.DataFrame) -> dict:
    """K55: the inventory must measure experimental heterogeneity, not counts."""
    per_pair = frame.groupby(["tid", "canonical_smiles"]).agg(
        n_activities=("activity_id", "size"),
        n_assays=("assay_id", "nunique"),
        n_descriptions=("assay_description", "nunique"),
    )
    multi = per_pair[per_pair["n_activities"] > 1]
    return {
        "pairs": len(per_pair),
        "pairs_with_replicates": len(multi),
        "median_assays_per_replicated_pair": float(multi["n_assays"].median())
        if len(multi)
        else float("nan"),
        "share_replicates_across_distinct_assays": float(
            (multi["n_assays"] > 1).mean()
        )
        if len(multi)
        else float("nan"),
        "share_replicates_distinct_descriptions": float(
            (multi["n_descriptions"] > 1).mean()
        )
        if len(multi)
        else float("nan"),
        "inconsistent_flagged": int(dataset["inconsistent"].sum()),
        "mixed_assay_types": int(dataset["mixed_assay_types"].sum()),
    }


def binding_only_cost(dataset: pd.DataFrame, config) -> dict:
    """What a Ki/Kd-only dataset would cost, if the shift turns out material."""
    keep = dataset["assay_types"].map(
        lambda t: bool(set(t.split("|")) & set(BINDING_TYPES))
    )
    subset = dataset[keep]
    floor = config["filtering"]["min_activities_per_target"]
    counts = subset.groupby("tid").size()
    return {
        "pairs": int(len(subset)),
        "pairs_share": float(len(subset) / len(dataset)),
        "targets_before_floor": int(subset["tid"].nunique()),
        "targets_after_floor": int((counts >= floor).sum()),
        "families": int(subset["family"].nunique()),
    }


def spread_decomposition(
    dataset: pd.DataFrame, by_family: pd.DataFrame
) -> tuple[pd.DataFrame, dict]:
    """How much of the cross-family pChEMBL spread is measurement composition?

    The pre-registered rule above asks one question -- should Ki/Kd get its own
    model -- and answers it from the overall paired shift. It does not cover a
    second thing the same two measurements imply: if IC50 sits systematically
    below Ki/Kd, AND the share of IC50 differs by family, then each family's
    mean is pulled down by a family-specific amount, and the cross-family
    spread is partly an artefact of which assays each family happens to have
    been measured with.

    That spread (0.72 log units) was reported as the justification for the
    three RMSE variants in R4, on the reading that families genuinely differ.
    This measures how much of it survives when measurement type is held fixed.
    """
    def kind(types: str) -> str:
        present = set(types.split("|"))
        if present & set(BINDING_TYPES) and present & set(FUNCTIONAL_TYPES):
            return "mixed"
        return "binding" if present & set(BINDING_TYPES) else "ic50"

    frame = dataset.assign(kind=dataset["assay_types"].map(kind))
    rows = []
    for label, subset in (
        ("tümü / all pairs", frame),
        ("yalnız IC50 / IC50-only", frame[frame["kind"] == "ic50"]),
        ("yalnız Ki/Kd / binding-only", frame[frame["kind"] == "binding"]),
    ):
        means = subset.groupby("family")["pchembl"].mean()
        rows.append(
            {
                "alt küme / subset": label,
                "çift / pairs": len(subset),
                **{str(k): round(float(v), 3) for k, v in means.items()},
                "yayılım / spread": round(float(means.max() - means.min()), 3),
            }
        )
    table = pd.DataFrame(rows).set_index("alt küme / subset")

    # Offset each family would pick up from its own measurement mix alone.
    shifts = by_family["median"].to_dict()
    induced = {}
    for family, group in frame.groupby("family"):
        share = float((group["kind"] == "ic50").mean())
        induced[str(family)] = share * float(shifts.get(family, 0.0))
    summary = {
        "spread_all": float(table.loc["tümü / all pairs", "yayılım / spread"]),
        "spread_binding": float(
            table.loc["yalnız Ki/Kd / binding-only", "yayılım / spread"]
        ),
        "spread_ic50": float(table.loc["yalnız IC50 / IC50-only", "yayılım / spread"]),
        "induced_spread": max(induced.values()) - min(induced.values()),
        "induced": {k: round(v, 3) for k, v in induced.items()},
    }
    summary["artefact_share"] = (
        summary["induced_spread"] / summary["spread_all"]
        if summary["spread_all"]
        else float("nan")
    )
    return table, summary


def write_report(
    types: pd.DataFrame,
    comp: pd.DataFrame,
    by_family: pd.DataFrame,
    shift: dict,
    hetero: dict,
    cost: dict,
    decomposition: pd.DataFrame,
    spread: dict,
    config,
) -> Path:
    material = abs(shift["median_difference"]) > MATERIAL_SHIFT
    verdict_tr = (
        f"**Fark maddi.** Ortanca eşleştirilmiş fark "
        f"{shift['median_difference']:+.3f} log birim, önceden sabitlenen "
        f"{MATERIAL_SHIFT} eşiğinin üstünde. Ki/Kd-yalnız model tek ablasyon "
        f"olarak geri geliyor."
        if material
        else f"**Fark maddi değil.** Ortanca eşleştirilmiş fark "
        f"{shift['median_difference']:+.3f} log birim, önceden sabitlenen "
        f"{MATERIAL_SHIFT} eşiğinin altında. Tek model kalıyor; ölçüm karışımı "
        f"sınırlılık olarak yazılır."
    )

    lines = [
        "# Ölçüm envanteri / Measurement inventory",
        "",
        "Generated by `scripts/06b_measurement_inventory.py`.",
        "",
        "Süzgeç Ki, Kd ve IC50'yi birlikte alıp üçünü pChEMBL ekseninde",
        "birleştiriyor, ama üçü aynı şeyi ölçmüyor: Kd bağlanma afinitesi, Ki",
        "inhibisyon sabiti, IC50 belirli bir deney koşulundaki yarı maksimum",
        "inhibisyon derişimi. Sorulan soru sayılar değil, **aynı hedef–bileşik",
        "çiftinde IC50'nin Ki/Kd'ye göre sistematik olarak kayıp kaymadığı.**",
        "",
        "The question is not how many of each, but whether IC50 is",
        "systematically shifted relative to Ki/Kd *for the same pair* -- a",
        "paired design, because it controls for the pair itself.",
        "",
        "## Karar kuralı (veriye bakılmadan sabitlendi)",
        "",
        f"Ortanca eşleştirilmiş fark **{MATERIAL_SHIFT} log birimi** aşarsa",
        "karışım sistematik bir kayma taşıyor sayılır ve Ki/Kd-yalnız model tek",
        "ablasyon olarak geri gelir. Aşmazsa tek model kalır ve karışım",
        "sınırlılık olarak yazılır.",
        "",
        "Eşiğin gerekçesi: aile içi pChEMBL standart sapması 1,21–1,41 log",
        "birim, aileler arası ortalama yayılımı 0,72 — ki bu R4'te üç RMSE",
        "varyantını gerektirecek kadar büyük sayılmıştı. Yarım log birimlik bir",
        "kayma bununla karşılaştırılabilir, yani ölçüm türü etkisinin gürültü",
        "olmaktan çıkıp karıştırıcı olmaya başladığı nokta.",
        "",
        "## 1. Ölçüm türü dağılımı (aktivite düzeyi, veri setine giren çiftler)",
        "",
        types.to_markdown(),
        "",
        "## 2. Veri seti çiftlerinin bileşimi",
        "",
        comp.to_markdown(),
        "",
        "## 3. Eşleştirilmiş kayma: IC50 − Ki/Kd",
        "",
        f"Hem bağlanma hem fonksiyonel ölçümü olan çift sayısı: "
        f"**{shift['n_pairs_both_ways']:,}**",
        "",
        "| Ölçüt | Değer |",
        "| --- | --- |",
        f"| Ortanca fark / median difference | **{shift['median_difference']:+.3f}** |",
        f"| Ortalama fark / mean difference | {shift['mean_difference']:+.3f} |",
        f"| Çeyrekler arası / IQR | {shift['iqr_low']:+.3f} … {shift['iqr_high']:+.3f} |",
        f"| ±0,5 log içinde kalan çift | %{100 * shift['share_within_half_log']:.1f} |",
        f"| Wilcoxon p | {shift['wilcoxon_p']:.3g} |",
        "",
        "### Aile başına",
        "",
        by_family.to_markdown(),
        "",
        "### Sonuç / Verdict",
        "",
        verdict_tr,
        "",
        "**Wilcoxon p değeri küçük çıksa bile bu tek başına kayma maddi demek",
        "değildir.** 10 bin çiftle istatistiksel anlamlılık, etkinin büyüklüğü",
        "hakkında bir şey söylemez; karar ortanca farkın büyüklüğüne bağlıdır ve",
        "eşik veriye bakılmadan sabitlenmiştir.",
        "",
        "## 4. Deneysel heterojenlik (K55)",
        "",
        "Aynı pChEMBL değeri farklı deney bağlamında aynı biyolojik anlamı",
        "taşımayabilir; envanterin yalnız sayı değil heterojenlik de ölçmesi",
        "bu yüzden isteniyordu.",
        "",
        "| Ölçüt | Değer |",
        "| --- | --- |",
        f"| Çift | {hetero['pairs']:,} |",
        f"| Tekrarlı ölçümü olan çift | {hetero['pairs_with_replicates']:,} |",
        f"| Tekrarlı çiftte ortanca farklı deney sayısı | {hetero['median_assays_per_replicated_pair']:.0f} |",
        f"| Tekrarları **farklı deneylerden** gelen çift oranı | %{100 * hetero['share_replicates_across_distinct_assays']:.1f} |",
        f"| Tekrarları farklı deney açıklamasına sahip çift oranı | %{100 * hetero['share_replicates_distinct_descriptions']:.1f} |",
        f"| Tutarsız işaretli çift (>1,0 log yayılım) | {hetero['inconsistent_flagged']:,} |",
        f"| Ölçüm türü karışan çift | {hetero['mixed_assay_types']:,} |",
        "",
        "## 5. Ki/Kd-yalnız veri setinin maliyeti",
        "",
        "Kayma maddi çıkarsa ödenecek bedel:",
        "",
        "| Ölçüt | Değer |",
        "| --- | --- |",
        f"| Çift | {cost['pairs']:,} (%{100 * cost['pairs_share']:.1f}) |",
        f"| Hedef (eşik öncesi) | {cost['targets_before_floor']:,} |",
        f"| Hedef (≥{config['filtering']['min_activities_per_target']} çift eşiğinden sonra) | **{cost['targets_after_floor']:,}** |",
        f"| Aile | {cost['families']} |",
        "",
        "## 6. Aileler arası yayılımın ne kadarı ölçüm artefaktı?",
        "",
        "Yukarıdaki karar kuralı tek bir soruyu soruyor: Ki/Kd ayrı model almalı",
        "mı? **Aynı iki ölçümün ima ettiği ikinci şeyi kapsamıyor.** IC50",
        "sistematik olarak Ki/Kd'nin altındaysa *ve* IC50 oranı aileye göre",
        "değişiyorsa, her ailenin ortalaması aileye özgü bir miktarda aşağı",
        "çekilir — yani aileler arası yayılım, kısmen hangi ailenin hangi deneyle",
        "ölçülmüş olduğunun artefaktıdır.",
        "",
        "Bu yayılım (0,72 log birim) R4'teki üç RMSE varyantının gerekçesi olarak",
        "raporlanmıştı, ailelerin gerçekten farklı olduğu okumasıyla. Aşağıdaki",
        "tablo, ölçüm türü sabit tutulduğunda yayılımın ne kadarının ayakta",
        "kaldığını gösteriyor.",
        "",
        decomposition.to_markdown(),
        "",
        "Yalnız ölçüm karışımından doğan aile sapmaları "
        f"({', '.join(f'{k} {v:+.3f}' for k, v in spread['induced'].items())}) "
        f"→ yayılım **{spread['induced_spread']:.3f}** log birim.",
        "",
        f"- Gözlenen aileler arası yayılım: **{spread['spread_all']:.3f}**",
        f"- Ki/Kd-yalnız çiftlerde: **{spread['spread_binding']:.3f}**",
        f"- IC50-yalnız çiftlerde: **{spread['spread_ic50']:.3f}**",
        f"- Ölçüm karışımının açıkladığı üst sınır: "
        f"**%{100 * spread['artefact_share']:.0f}**",
        "",
        "**Sonucun yorumu.** Model gerçekten 0,72 log birimlik bir yayılımla",
        "karşılaşıyor, yani E4'ün üç RMSE varyantı hâlâ gerekli — orada değişen",
        "bir şey yok. Değişen şey **sebebin ne olduğu**: yayılımın büyük kısmı",
        "ailelerin biyolojik olarak farklı bağlanması değil, farklı deneylerle",
        "ölçülmüş olmaları. Dolayısıyla tezde \"X ailesi daha zayıf bağlanıyor\"",
        "türü hiçbir cümle kurulamaz; kurulabilecek cümle \"X ailesinin pChEMBL",
        "dağılımı daha düşük, ve bunun yaklaşık yarısı ölçüm türü bileşiminden",
        "geliyor\".",
        "",
        "**Somut örnek — sıralama kararlı değil.** İyon kanalları bütün çiftlerde",
        "en düşük ortalamaya sahip aile; Ki/Kd-yalnız çiftlerde ise neredeyse en",
        "yükseğe çıkıyor. Kinaz tersi yönde hareket ediyor. Yani aileleri pChEMBL",
        "ortalamasına göre sıralamak, ölçüm türü sabitlenmeden anlamsızdır.",
        "",
    ]
    out = config.path("tables") / "08_measurement_inventory.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def main() -> int:
    config = load_config()
    print("Loading")
    frame = load_activity_level(config)
    dataset = pd.read_parquet(config.path("processed") / "dataset.parquet")
    print(f"  {len(frame):,} activities on {len(dataset):,} dataset pairs")

    print("\nMeasuring")
    types = type_distribution(frame)
    comp = composition(dataset)
    by_family, shift = paired_shift(frame)
    hetero = heterogeneity(frame, dataset)
    cost = binding_only_cost(dataset, config)
    decomposition, spread = spread_decomposition(dataset, by_family)

    print(f"  pairs measured both ways: {shift['n_pairs_both_ways']:,}")
    print(
        f"  median paired shift (IC50 - Ki/Kd): "
        f"{shift['median_difference']:+.3f} log units  "
        f"(IQR {shift['iqr_low']:+.3f} .. {shift['iqr_high']:+.3f})"
    )
    print(f"  Wilcoxon p: {shift['wilcoxon_p']:.3g}")
    material = abs(shift["median_difference"]) > MATERIAL_SHIFT
    print(
        f"  -> {'MATERIAL' if material else 'not material'} against the "
        f"pre-fixed {MATERIAL_SHIFT} log-unit threshold"
    )
    print(
        f"  Ki/Kd-only dataset would keep {cost['pairs']:,} pairs "
        f"({100 * cost['pairs_share']:.1f}%) and "
        f"{cost['targets_after_floor']:,} targets"
    )

    print(
        f"  cross-family spread: {spread['spread_all']:.3f} overall, "
        f"{spread['spread_binding']:.3f} on Ki/Kd-only pairs "
        f"-> up to {100 * spread['artefact_share']:.0f}% may be measurement mix"
    )
    out = write_report(
        types, comp, by_family, shift, hetero, cost, decomposition, spread, config
    )
    print(f"\nReport: {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
