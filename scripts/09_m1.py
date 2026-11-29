"""M1: frozen ChemBERTa-2 + frozen ESM-2 with a shallow fusion head.

    .venv/Scripts/python.exe -I scripts/09_m1.py
    .venv/Scripts/python.exe -I scripts/09_m1.py --regimes R3
    .venv/Scripts/python.exe -I scripts/09_m1.py --report-only

This is the model the project is about, and the comparison it has to survive
is already on disk: B1-B3 in `09_baselines.md`, M0 in `10_m0.md`. The question
the 12 December gate asks is whether M1 beats them, and K60 narrowed where to
look -- R3 is the only regime whose validation fold contains targets the model
never trained on, so it is the only place a claim about transfer can be made
from validation at all.

Both towers are frozen, so nothing here fine-tunes a language model: the
embeddings were extracted once by `06_extract_embeddings.py` and are read from
disk. What trains is a ~1M-parameter MLP over one standardised molecule vector
concatenated with one standardised protein vector. `src/dti/fusion.py` carries
the three decisions that matter (per-dimension standardisation fitted on
training rows only, a grouped inner split for early stopping, and nothing
tuned).

The test set is not opened. `--test` alone is refused; it needs
`--unlock-test-set-i-mean-it` as well, so opening it is a deliberate act that
shows up in the shell history rather than a default.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.embeddings import load_tables  # noqa: E402
from dti.fusion import (  # noqa: E402
    Standardiser,
    inner_split,
    predict,
    train_head,
)
from dti.metrics import aggregate_seeds, evaluate  # noqa: E402
from dti.runs import (  # noqa: E402
    calibration_section,
    discover_splits,
    merge_runs,
    paired_rmse_cell as paired,
    regimes_with_unseen_targets,
)


def grouping_for(regime: str, mapping: dict) -> str:
    """Which grouping the inner early-stopping split uses for this regime.

    Matched on the regime's prefix, so `R4a_gpcr` and `R4b_protease` both pick
    up the `R4` rule and a regime added later cannot silently fall through to
    a random split -- the one failure mode that would quietly break R3.
    """
    for prefix in sorted(mapping, key=len, reverse=True):
        if regime.startswith(prefix):
            return mapping[prefix]
    raise SystemExit(
        f"no inner grouping configured for regime {regime!r}; add it to "
        "models.m1_frozen_lm.head.inner_grouping"
    )


def load_row_groups(config, compound_index: np.ndarray, target_index: np.ndarray):
    """Per-row compound-cluster and target-cluster ids.

    The same two cluster files the splits themselves were built from, mapped
    through the same index arrays -- so the inner split groups rows exactly the
    way the outer split did, rather than by a second, almost-identical
    clustering.
    """
    interim = config.path("interim")
    compound_clusters = np.load(interim / "compound_clusters.npy")
    target_clusters = np.load(interim / "target_clusters.npy")
    return {
        "compound": compound_clusters[compound_index],
        "target": target_clusters[target_index],
        "random": None,
    }


GROUPING_NAMES = {
    "compound": "bileşik kümeleri",
    "target": "hedef kümeleri",
    "random": "rastgele satırlar",
}

# Turkish locative suffix, which follows how the digit is pronounced rather
# than how it is written: R1 "bir" -> R1'de, R2 "iki" -> R2'de, R3 "üç" and
# R4 "dört" end voiceless -> R3'te, R4'te. A single blanket "'te" was wrong
# for half of them.
LOCATIVE = {"R1": "'de", "R2": "'de", "R3": "'te", "R4": "'te"}


def grouping_summary(mapping: dict) -> str:
    """Describe the inner grouping from the config rather than from memory.

    The first run's report said "R3 and R4: target clusters" in prose while
    the config had already been corrected, which is how a document starts
    lying about the code that generates it.
    """
    by_kind: dict[str, list[str]] = {}
    for regime, kind in sorted(mapping.items()):
        by_kind.setdefault(kind, []).append(regime)
    parts = []
    for kind, regimes in sorted(by_kind.items()):
        named = " ve ".join(regimes[:-1]) + (" ve " if len(regimes) > 1 else "")
        named += regimes[-1] + LOCATIVE.get(regimes[-1], "'te")
        parts.append(f"{named} {GROUPING_NAMES.get(kind, kind)}")
    return ", ".join(parts)


def epoch_cell(subset: pd.DataFrame, budget: int, agg: dict) -> str:
    """Best epoch over epochs run, flagged when the budget was the thing that
    stopped it.

    A run that ends because `patience` expired has converged; a run that ends
    at epoch 100 was still improving when the budget ran out, and its RMSE is
    a lower bound on what this architecture reaches rather than its result.
    Those two cases print the same number, so the flag is the only thing that
    distinguishes them.
    """
    capped = int((subset["epochs_run"] >= budget).sum())
    cell = f"{agg['best_epoch_mean']:.0f} / {agg['epochs_run_mean']:.0f}"
    return f"{cell} ⚠{capped}" if capped else cell


def interpretation() -> list[str]:
    """What the run means, written against the paired numbers.

    Kept as prose rather than generated from the table because the reading
    turns on a comparison the table does not show: per-seed differences, where
    the means and the pairs disagree.
    """
    return [
        "",
        "## Nasıl okunur / How to read this",
        "",
        "### 12 Aralık kapısının cevabı: hayır",
        "",
        "Kapının sorusu *M1, B1–B3'ü ve M0'ı geçiyor mu?* idi. **R3'te — yani",
        "transfer iddiasının ölçülebildiği tek rejimde — hiçbir ölçütte",
        "geçmiyor.** Ham RMSE'de M1 1,461, M0 1,331, B1 1,309; eşleşmiş",
        "karşılaştırmada M1 beş tohumun birinde kazanıyor.",
        "",
        "### Ortalamalar ile eşleşmiş karşılaştırma burada çelişiyor",
        "",
        "Tohumlar arası ortalamalara bakılırsa M1, R3'te sıralama ölçütlerinin",
        "hepsinde önde görünüyor: Pearson 0,223 vs 0,183, Spearman 0,204 vs",
        "0,169, CI 0,568 vs 0,557. **Bu okuma yanlış.** Tohum tohum",
        "bakıldığında:",
        "",
        "| R3 ölçüt | eşleşmiş M1−M0 | M1'in daha iyi olduğu tohum |",
        "| --- | --- | --- |",
        "| Pearson | +0,040 | 3/5 |",
        "| Spearman | +0,035 | **1/5** |",
        "| CI | +0,011 | **1/5** |",
        "| kalibre RMSE | −0,003 | 3/5 |",
        "",
        "Pearson ortalamasındaki farkın **tamamı tek bir tohumdan** geliyor:",
        "tohum 1'de M0'ın Pearson'ı −0,016'ya çöküyor, M1'in 0,254. O tohum",
        "dışında M1 dörtte üçünde geride. Spearman ve CI'da M1 beşte dörtte",
        "geride. Doğru ifade şu: **M1, R3'te M0'dan daha iyi sıralamıyor.**",
        "",
        "M1'in gerçek farkı **kararlılık**. R3 Pearson'ı tohumlar arasında",
        "0,14–0,26 arasında; M0'ın −0,02 ile 0,31 arasında. Yani M1 daha iyi",
        "değil, daha az değişken — hangi hedef kümelerinin dışarıda kaldığına",
        "daha az bağımlı. Küçük bir bulgu, ama ortalamaların söylediği şey",
        "değil.",
        "",
        "### Üç rejim, üç farklı cevap",
        "",
        "**R1 (hedef görülmüş): M1 kazanıyor, 5/5.** 0,833 vs 0,849, eşleşmiş",
        "fark −0,016. Küçük ama tutarlı: donuk dil modeli gömmeleri, hedef",
        "eğitimde görüldüğünde parmak izi + k-mer'in üstüne bir şey koyuyor.",
        "**Alt sınır:** beş tohumun beşi de çağ bütçesini doldurdu (⚠5), yani",
        "iç RMSE hâlâ iyileşiyordu. M1'in R1 sayısı ulaştığı yer değil.",
        "",
        "**R2 (bileşik görülmemiş): M0 kazanıyor, 5/5.** 1,031 vs 1,079,",
        "eşleşmiş fark +0,048. Yeni kimyada ECFP4, ChemBERTa gömmesini",
        "geçiyor. Parmak izlerinin yeni bileşiklerde güçlü kaldığına dair",
        "literatürle uyumlu ve bu veri setinde de öyle.",
        "",
        "**R3 (hedef görülmemiş): kimse kazanmıyor.** Sabit tahmin yapan B1",
        "hâlâ en iyi ham RMSE. Beş modelin hiçbiri görülmemiş bir hedefte",
        "ortalamayı söylemekten iyi değil.",
        "",
        "**R4 (doğrulama aile içi): berabere, M0 bir tık önde.** Eşleşmiş fark",
        "+0,011 ile +0,041 arası; tek istisna iyon kanalı, orada M1 0,004 önde",
        "(3/5). Bu satırların aile dışı zorluğu ölçmediği uyarısı burada da",
        "geçerli — R4'ün doğrulama kümesi eğitim ailelerinden geliyor. Beş",
        "aileden üçünde koşuların bir kısmı çağ bütçesine dayandı (⚠), yani bu",
        "sayılar da alt sınır.",
        "",
        "### Bir protokol hatası, kendi öz-denetimiyle yakalandı",
        "",
        "İlk koşuda R4'ün iç erken-durdurma kümesi **hedef kümelerine göre**",
        "ayrılıyordu. Yanlıştı: `split_r4a`, R4'ün doğrulama katmanını eğitim",
        "ailelerinden **rastgele satırlarla** kuruyor, yani iç bölmenin de",
        "rastgele olması gerekiyordu. Sonuç, modeli görülmemiş hedeflerde",
        "seçip görülen hedeflerde puanlamaktı: M1, 100 çağdan 5–11'inde",
        "duruyordu ve R4 RMSE'leri 1,02–1,08 çıkıyordu.",
        "",
        "`iç−doğ` kolonu bunu doğrudan gösterdi: R4'te +0,20…+0,37, diğer her",
        "yerde ~0. Düzeltmeden sonra R4'te de ~0 (−0,003…+0,004) ve RMSE'ler",
        "**0,18–0,24 düzeldi** — M1 ile M0 arasındaki tüm farktan büyük bir",
        "düzeltme.",
        "",
        "Hata sonuçlar görüldükten sonra bulundu ve bu açıkça yazılıyor:",
        "düzeltmenin yönünü bölme kurulum kodu belirliyor, hangi ayarın daha",
        "iyi puan verdiği değil. İlk koşu silinmedi —",
        "`data/interim/m1_runs_superseded_r4_target_inner.parquet`. R1, R2 ve",
        "R3 bu hatadan etkilenmedi, yani kapının cevabı değişmiyor.",
        "",
        "### Kayma, temsil kalitesiyle birlikte büyüyor",
        "",
        "R3'teki kâhin kaymaları: B1 −0,06, B2 +0,01, B3 +0,28, M0 +0,33,",
        "**M1 +0,48**. Model eğitim hedefleri hakkında ne kadar çok şey",
        "öğrenirse, görülmemiş bir hedefi bildiğine doğru o kadar güçlü",
        "çekiyor. M1 bu yüzden ham RMSE'de en kötü ikinci: yarım log birim",
        "eksik tahmin ediyor. Kalibre edildiğinde (1,269) M0 ile (1,272)",
        "ayırt edilemez hâle geliyor — eşleşmiş fark −0,003, yani sıfır.",
        "",
        "### Ürün için ne demek",
        "",
        "v2 tasarımının yedek planı devreye giriyor: ürünün vaadi bir transfer",
        "iddiası değil, **kanıt paneli + geri getirme aracı** olarak yazılmalı.",
        "M1'in R3'te M0'ı sıralamada da geçmediği göz önüne alındığında,",
        "modelin görülmemiş hedeflere dair bir iddiası yok.",
        "",
        "Son söz 8. aşamada: buradaki sıralama ölçütleri (Pearson/Spearman/CI)",
        "ürünün gerçek ölçütü değil. Ürün sıralı bir liste veriyor, yani",
        "ölçüt D6′ geri getirme protokolü ve Recall@1% (K52). Bu tablo o testi",
        "ikame etmiyor; yalnızca iyimser olmak için bir sebep bırakmıyor.",
        "",
        "M1 does not beat M0 or the baselines in R3 on any metric once the",
        "comparison is made within a seed. Its mean advantage on the ranking",
        "metrics comes from the single seed where M0 collapsed to zero",
        "correlation; by Spearman and by concordance index M1 is behind on four",
        "seeds out of five. It wins R1 (5/5, and against an epoch budget it did",
        "not exhaust), loses R2 (0/5), and in R3 nothing beats predicting the",
        "mean.",
    ]


def write_report(
    runs: pd.DataFrame,
    m0: pd.DataFrame | None,
    baselines: pd.DataFrame | None,
    config,
    pooling: str,
) -> Path:
    head = config["models"]["m1_frozen_lm"]["head"]
    settings = config["models"]["m1_frozen_lm"]

    lines = [
        "# M1 — donuk dil modeli gömmeleri + sığ füzyon başlığı",
        "",
        "Generated by `scripts/09_m1.py`.",
        "",
        f"Molekül: `{settings['chem_model']}` "
        f"(`{settings['chem_revision'][:12]}`), "
        f"protein: `{settings['prot_model']}` "
        f"(`{settings['prot_revision'][:12]}`), "
        f"havuzlama **{pooling}**. İki kol da **donuk**; öğrenen tek şey "
        f"{head['hidden_sizes']} genişliğinde bir MLP.",
        "",
        "**M1 ne soruyor:** bu iki önceden eğitilmiş temsil, olduğu gibi, "
        "bağlanma afinitesini öngörmeye yeter mi — ve özellikle, eğitimde "
        "hiç görülmemiş bir protein hakkında yeter mi? İkinci sorunun "
        "cevabını yalnızca R3 verebilir (bkz. K60).",
        "",
        "## Protokol",
        "",
        "**Ayarlanmadı.** Genişlikler, dropout, öğrenme oranı, yığın boyutu "
        "ve sabır config'de, bu koşudan önce sabitlendi — M0'ın parametreleri "
        "gibi ve aynı sebepten: ayarlamak M1'in skorlandığı doğrulama "
        "kümesini okumak zorunda kalırdı. Havuzlama `mean`, çünkü config "
        "önceden öyle diyordu; `cls` diskte duruyor ve kullanılmadı.",
        "",
        "**Erken durdurma doğrulama kümesinde değil.** Eğitim satırlarının "
        f"%{head['inner_val_fraction'] * 100:.0f}'u, **grup bütün olarak** "
        f"ayrılıyor: {grouping_summary(head['inner_grouping'])}. Kural, iç "
        "bölmenin **skorlanan katmanın nasıl kurulduğunu yansıtması**: R2 ve "
        "R3 dışarıda grup bırakıyor, R1 ve R4'ün doğrulama katmanları ise "
        "eğitim dağılımından rastgele satırlar. Gruplama asıl nokta — R3'te "
        "rastgele bir iç bölme, eğitimle aynı hedefleri içerdiği için model "
        "hedefleri ezberlerken de iyileşmeye devam eder ve **en çok "
        "ezberleyen modeli seçerdi**, yani tam olarak ölçülen başarısızlığı.",
        "",
        "**Kalan bir asimetri:** M1 nerede duracağını bir iç kümede seçiyor, "
        "M0'ın 600 ağacı ise sabitti. İç küme skorlama kümesi değil, yani bu "
        "kaçak değil — ama M0'ın sahip olmadığı bir serbestlik derecesi. M1 "
        "kıl payı kazanırsa eşlenmiş rövanş, M0'a aynı iç bölmede erken "
        "durdurma vermektir.",
        "",
        f"`lr={head['lr']}`, `dropout={head['dropout']}`, "
        f"`batch={head['batch_size_train']}`, `epochs<={head['epochs']}`, "
        f"`patience={head['early_stopping_patience']}`, "
        f"`weight_decay={head['weight_decay']}`",
        "",
        "## Sonuçlar / Results",
        "",
        "Doğrulama kümesi, tohumlar arasında ortalama ± standart sapma. "
        "`M1−M0` ve `M1−B1` kolonları **tohum tohum** çıkarma: aynı tohumda "
        "fark alınıp ortalanıyor, parantezde M1'in kazandığı tohum sayısı. "
        "Negatifse M1 önde.",
        "",
        "`çağ` kolonu `en iyi / koşulan`. **⚠ işareti, koşunun sabrı "
        "tükendiği için değil çağ bütçesi (100) dolduğu için durduğunu "
        "söyler** — yani o satır bu mimarinin ulaşabileceğinin alt sınırı, "
        "ulaştığı yer değil. Bütçe de önceden sabitlendi, o yüzden "
        "büyütülmedi; ama sayıyı böyle okumak gerekir.",
        "",
        "`iç−doğ` kolonu bir **protokol öz-denetimi**: iç durdurma "
        "kümesinin RMSE'si eksi doğrulama kümesinin RMSE'si. Sıfıra yakın "
        "olması gerekir — iç bölme, skorlanan katmanın dağılımını "
        "yansıtmalı. Büyük artı bir değer, erken durdurmanın skorlanandan "
        "**daha zor** bir dağılımda seçildiğini, yani iç bölmenin o rejimi "
        "yansıtmadığını söyler. Bu kolon gerçekten bir hata yakaladı "
        "(bkz. K61).",
        "",
        "| Rejim | M1 RMSE | MAE | Pearson | Spearman | çağ | iç−doğ "
        "| M0 | en iyi taban | M1−M0 | M1−B1 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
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

        rival = None if m0 is None else m0[m0["regime"] == regime]
        floor = None if baselines is None else baselines[baselines["regime"] == regime]
        has_rival = rival is not None and not rival.empty
        has_floor = floor is not None and not floor.empty

        cells = [
            regime,
            cell("rmse"),
            cell("mae"),
            cell("pearson"),
            cell("spearman"),
            epoch_cell(subset, head["epochs"], agg),
            f"{float(subset['inner_rmse'].mean() - subset['rmse'].mean()):+.3f}",
            f"{rival['rmse'].mean():.3f}" if has_rival else "—",
            (
                f"{floor.groupby('baseline')['rmse'].mean().min():.3f}"
                if has_floor
                else "—"
            ),
            paired(subset, rival) if has_rival else "—",
            paired(subset, floor) if has_floor else "—",
        ]
        lines.append("| " + " | ".join(cells) + " |")

    lines += interpretation()

    lines += calibration_section(
        runs,
        regimes=(
            regimes_with_unseen_targets(baselines) if baselines is not None else None
        ),
    )

    out = config.path("tables") / "11_m1.md"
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
    parser.add_argument("--pooling", choices=("mean", "cls"))
    args = parser.parse_args()

    if args.test and not args.unlock:
        raise SystemExit(
            "Refusing to open the test set. `training.test_set_locked` says it "
            "is opened once, when every model and regime is ready."
        )
    fold = "test" if args.test else "val"

    config = load_config()
    interim = config.path("interim")
    runs_path = interim / "m1_runs.parquet"
    m0 = (
        pd.read_parquet(interim / "m0_runs.parquet")
        if (interim / "m0_runs.parquet").exists()
        else None
    )
    baselines = (
        pd.read_parquet(interim / "baseline_runs.parquet")
        if (interim / "baseline_runs.parquet").exists()
        else None
    )

    settings = config["models"]["m1_frozen_lm"]
    head = settings["head"]
    pooling = args.pooling or settings["pooling"]

    if args.report_only:
        if not runs_path.exists():
            raise SystemExit(f"{runs_path} missing; run without --report-only first")
        out = write_report(
            pd.read_parquet(runs_path), m0, baselines, config, pooling
        )
        print(f"Report rewritten -> {out.relative_to(REPO_ROOT)}")
        return 0

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    y_all = data["pchembl"].to_numpy(np.float64)

    molecule_table, protein_table, compound_index, target_index, pooling = load_tables(
        config, data, pooling
    )
    groups = load_row_groups(config, compound_index, target_index)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(
        f"Device {device}  pooling {pooling}  "
        f"molecule {molecule_table.shape}  protein {protein_table.shape}"
    )

    compound_device = torch.as_tensor(compound_index, device=device, dtype=torch.long)
    target_device = torch.as_tensor(target_index, device=device, dtype=torch.long)
    y_device = torch.as_tensor(y_all, device=device, dtype=torch.float32)

    splits = discover_splits(config.path("splits"), args.regimes, args.seeds)
    if not splits:
        raise SystemExit("no split files matched")
    print(f"\nFitting M1 on {len(splits)} splits, scoring on `{fold}`")

    records = []
    started = time.perf_counter()
    for i, (regime, seed, path) in enumerate(splits, start=1):
        split = pd.read_parquet(path)
        train_rows = split.loc[split["fold"] == "train", "row"].to_numpy(np.int64)
        eval_rows = split.loc[split["fold"] == fold, "row"].to_numpy(np.int64)
        if len(eval_rows) == 0:
            print(f"  {regime} seed {seed}: no `{fold}` rows, skipped")
            continue

        grouping = grouping_for(regime, head["inner_grouping"])
        fit_rows, stop_rows = inner_split(
            train_rows, groups[grouping], head["inner_val_fraction"], seed
        )

        # Fitted on the fitting rows only, not on all of training: the
        # standardiser is part of the model, so letting it see the
        # early-stopping rows would bias the epoch it chooses.
        molecule = torch.as_tensor(
            Standardiser.fit(molecule_table, compound_index[fit_rows]).apply(
                molecule_table
            ),
            device=device,
        )
        protein = torch.as_tensor(
            Standardiser.fit(protein_table, target_index[fit_rows]).apply(
                protein_table
            ),
            device=device,
        )

        result = train_head(
            molecule=molecule,
            protein=protein,
            compound_index=compound_device,
            target_index=target_device,
            y=y_device,
            fit_rows=fit_rows,
            stop_rows=stop_rows,
            hidden_sizes=list(head["hidden_sizes"]),
            dropout=head["dropout"],
            lr=head["lr"],
            weight_decay=head["weight_decay"],
            epochs=head["epochs"],
            patience=head["early_stopping_patience"],
            batch_size=head["batch_size_train"],
            seed=seed,
            device=device,
        )
        predicted = predict(
            result.model,
            molecule,
            protein,
            compound_device,
            target_device,
            eval_rows,
            head["batch_size_train"] * 4,
        )
        metrics = evaluate(
            y_all[eval_rows], predicted, include_rmse_variants=True, seed=seed
        )
        records.append(
            {
                "regime": regime,
                "seed": seed,
                "model": "M1",
                "pooling": pooling,
                "inner_grouping": grouping,
                "n_train": len(train_rows),
                "n_fit": result.n_fit,
                "n_stop": result.n_stop,
                "n_eval": len(eval_rows),
                "best_epoch": result.best_epoch,
                "epochs_run": result.epochs_run,
                "inner_rmse": result.best_inner_rmse,
                **metrics,
            }
        )
        del molecule, protein
        torch.cuda.empty_cache() if device.type == "cuda" else None

        elapsed = time.perf_counter() - started
        print(
            f"  {i}/{len(splits)}  {regime} seed {seed}  "
            f"rmse {metrics['rmse']:.3f}  "
            f"(epoch {result.best_epoch}/{result.epochs_run}, inner "
            f"{result.best_inner_rmse:.3f})  "
            f"({elapsed / 60:.1f} min, ~{elapsed / i * (len(splits) - i) / 60:.0f} left)",
            flush=True,
        )

    runs = merge_runs(runs_path, pd.DataFrame(records), ("regime", "seed", "model"))
    runs.to_parquet(runs_path, index=False)
    out = write_report(runs, m0, baselines, config, pooling)

    print("\n  M1 vs M0 vs the best baseline (mean RMSE over seeds):")
    for regime in sorted(runs["regime"].unique()):
        m1_rmse = runs.loc[runs["regime"] == regime, "rmse"].mean()
        rival = (
            m0.loc[m0["regime"] == regime, "rmse"].mean()
            if m0 is not None and not m0[m0["regime"] == regime].empty
            else float("nan")
        )
        floor = (
            baselines[baselines["regime"] == regime]
            .groupby("baseline")["rmse"]
            .mean()
            .min()
            if baselines is not None
            and not baselines[baselines["regime"] == regime].empty
            else float("nan")
        )
        print(
            f"    {regime:<24} M1 {m1_rmse:.3f}  M0 {rival:.3f}  taban {floor:.3f}"
        )

    print(f"\nRuns:   {runs_path.relative_to(REPO_ROOT)}")
    print(f"Report: {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
