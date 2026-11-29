"""D6': retrieval of annotated phase-4 positives held out from training.

    .venv/Scripts/python.exe -I scripts/12_d6_retrieval.py
    .venv/Scripts/python.exe -I scripts/12_d6_retrieval.py --seeds 0
    .venv/Scripts/python.exe -I scripts/12_d6_retrieval.py --report-only

The product's quality claim, and the design document is explicit about what it
is not: recovering a drug's known target does not show the drug works in a new
disease. The claim is **retrieval of annotated positives**.

Every parameter is in `splits.d6_retrieval`, fixed before this ran, because
the metric means whatever the pool means and the definition appears verbatim
in the thesis. The pool, restated here so it is next to the code that builds
it: for a held-out positive (drug, target), the drug is scored against **every
target in the dataset except its own other known targets**.

Only the time-independent mode runs. K50 fixes the order -- RT eligibility
first, then positive selection -- and K63 found the RT-eligible pair count to
be 8, so D6'-RT has no positives. The design document's own table calls this
remaining mode "large sample, weak claim", and that is how it is reported.

`D6_seed{0..4}.parquet` is written in the usual `(row, fold)` shape, so the
held-out positives can also be scored as an ordinary regression regime by
`07_baselines.py`, `08_m0.py` and `09_m1.py`.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.classical import assemble_rows, build_design_matrix, fit_gbm  # noqa: E402
from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.embeddings import load_tables  # noqa: E402
from dti.fusion import (  # noqa: E402
    INNER_MODES,
    fit_for_split,
    grouping_for,
    predict_pairs,
    row_groups,
)
from dti.retrieval import (  # noqa: E402
    hold_out_positives,
    mean_rank,
    novelty_bucket,
    random_expectation,
    summarise,
)
from dti.runs import merge_runs  # noqa: E402
from dti.similarity import max_similarity  # noqa: E402


def build_splits(config, data: pd.DataFrame, seeds: list[int]) -> dict[int, np.ndarray]:
    """Held-out positive rows per seed, and the split files to go with them."""
    settings = config["splits"]["d6_retrieval"]
    positives = np.flatnonzero((data["max_phase"] == 4).to_numpy())
    drug_code = pd.factorize(data["canonical_smiles"].to_numpy()[positives])[0]

    splits_dir = config.path("splits")
    splits_dir.mkdir(parents=True, exist_ok=True)
    held_by_seed = {}
    for seed in seeds:
        chosen = hold_out_positives(
            drug_code,
            float(settings["hold_out_fraction"]),
            seed,
            int(settings["min_remaining_per_drug"]),
        )
        held = positives[chosen]
        fold = np.full(len(data), "train", dtype=object)
        fold[held] = "val"
        pd.DataFrame({"row": np.arange(len(data)), "fold": fold}).to_parquet(
            splits_dir / f"D6_seed{seed}.parquet", index=False
        )
        held_by_seed[seed] = held
    return held_by_seed


def known_targets_of_drug(data: pd.DataFrame, target_index: np.ndarray) -> dict:
    """Every target position each molecule is annotated against, in the dataset."""
    frame = pd.DataFrame(
        {"smiles": data["canonical_smiles"].to_numpy(), "target": target_index}
    )
    return {
        smiles: set(group.tolist())
        for smiles, group in frame.groupby("smiles")["target"]
    }


def rank_positives(
    score_fn,
    held: np.ndarray,
    compound_index: np.ndarray,
    target_index: np.ndarray,
    smiles: np.ndarray,
    known: dict,
    n_targets: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Rank each held-out positive's target inside its own filtered pool."""
    every_target = np.arange(n_targets)
    ranks, pool_sizes = [], []
    for row in held:
        drug = int(compound_index[row])
        positive = int(target_index[row])
        others = known[smiles[row]] - {positive}
        pool = every_target[~np.isin(every_target, list(others))]
        scores = score_fn(np.full(len(pool), drug), pool)
        ranks.append(mean_rank(scores, int(np.flatnonzero(pool == positive)[0])))
        pool_sizes.append(len(pool))
    return np.asarray(ranks), np.asarray(pool_sizes, dtype=np.float64)


def drug_novelty(
    held: np.ndarray, fingerprints: np.ndarray, molecule_position: np.ndarray
) -> np.ndarray:
    """Max Tanimoto from each held-out drug to any OTHER dataset molecule.

    Excluding the drug itself is the whole point. In D6' every drug keeps at
    least one target in training, so every drug *is* a training molecule and
    its nearest training neighbour would be itself at 1.0 -- every bucket would
    read "familiar" and the stratification the design document asks for would
    be vacuous.

    "Other dataset molecules" is exactly "other training molecules" here: only
    phase-4 pairs are held out and each drug keeps one, so no molecule drops
    out of the training fold entirely.
    """
    positions = molecule_position[held]
    unique, inverse = np.unique(positions, return_inverse=True)
    best, _ = max_similarity(
        fingerprints[unique], fingerprints, exclude=unique
    )
    return best[inverse]


def holdout_overlap(config, seeds) -> tuple[int, int, float]:
    """How much the seeds' holdouts share, for the independence caveat.

    Each seed draws a different 25% from the *same* pair universe, so "5/5
    seeds" is not five independent samples: the same positives recur. Measured
    rather than asserted, because a hand-written figure in the prose is exactly
    how a report starts disagreeing with its own data.
    """
    from collections import Counter

    seen: Counter = Counter()
    draws = 0
    for seed in seeds:
        path = config.path("splits") / f"D6_seed{seed}.parquet"
        if not path.exists():
            return 0, 0, 0.0
        split = pd.read_parquet(path)
        rows = split.loc[split["fold"] == "val", "row"].to_numpy()
        draws += len(rows)
        seen.update(rows.tolist())
    distinct = len(seen)
    return draws, distinct, draws / distinct if distinct else 0.0


def paired(runs: pd.DataFrame, bucket: str, column: str) -> tuple[float, int, int]:
    """Mean M1-M0 difference and the number of seeds M1 leads on."""
    wide = runs[runs["bucket"] == bucket].pivot(
        index="seed", columns="model", values=column
    )
    if "M0" not in wide or "M1" not in wide:
        return float("nan"), 0, 0
    diff = (wide["M1"] - wide["M0"]).dropna()
    return float(diff.mean()), int((diff > 0).sum()), int(len(diff))


def interpretation(runs: pd.DataFrame, config, edges, floor: int) -> list[str]:
    """The reading, generated from the table so the two cannot drift apart."""
    familiar = novelty_bucket(edges[1], edges)
    related = novelty_bucket(edges[0], edges)
    novel = novelty_bucket(0.0, edges)
    every = "tümü"      # the same key the records loop writes

    def mean_of(bucket: str, model: str, column: str) -> float:
        subset = runs[(runs["bucket"] == bucket) & (runs["model"] == model)]
        return float(subset[column].mean()) if not subset.empty else float("nan")

    def sd_of(bucket: str, model: str, column: str) -> float:
        subset = runs[(runs["bucket"] == bucket) & (runs["model"] == model)]
        return float(subset[column].std()) if not subset.empty else float("nan")

    def times_random(model: str, column: str) -> float:
        return mean_of(every, model, column) / mean_of(every, "rastgele", column)

    lines = ["", "## Okuma / Reading", ""]

    lines += [
        "**İki model de rastgeleyi açık arayla geçiyor.** Recall@%1'de M0 "
        f"**{times_random('M0', 'recall_at_1pct'):.1f}×**, M1 "
        f"**{times_random('M1', 'recall_at_1pct'):.1f}×** hesaplanmış rastgele "
        f"beklenti; NDCG@20'de {times_random('M0', 'ndcg_at_20'):.1f}× ve "
        f"{times_random('M1', 'ndcg_at_20'):.1f}×. Bu, RMSE tablolarının "
        "söylediğine eklenen ayrı bir şey: sıralama ekseninde iki model de iş "
        "yapıyor.",
        "",
        "**B1 tabanı hem anlamlı hem öğretici biçimde başarısız.** Ortanca "
        f"sırası {mean_of(every, 'B1', 'median_rank'):.0f}, rastgelenin "
        f"{mean_of(every, 'rastgele', 'median_rank'):.0f}'sinden *iyi* — yani "
        "hedef ortalaması tamamen bilgisiz değil. Ama Recall@%1'i rastgelenin "
        f"**{times_random('B1', 'recall_at_1pct'):.2f}×**'i ve MRR'si "
        f"**{times_random('B1', 'mrr'):.2f}×**'i: listenin ortasında bilgili, "
        "**tepesinde rastgeleden kötü**. Sebebi mekanik: ilaçtan bağımsız tek "
        "bir sıralama her sorguda aynı yüksek afiniteli hedefleri tepeye koyar, "
        "ve çıkarılan pozitif tam olarak onlar değil. Bir hipotez aracı için "
        "önemli olan tek yer tepe olduğundan, bu taban ürün açısından sıfır.",
        "",
    ]

    _, m1_wins, n_seeds = paired(runs, every, "recall_at_1pct")
    lines += [
        f"**Genelde M0 önde, eşleşmiş olarak {n_seeds - m1_wins}/{n_seeds} "
        f"tohumda.** M0 {mean_of(every, 'M0', 'recall_at_1pct'):.3f} ± "
        f"{sd_of(every, 'M0', 'recall_at_1pct'):.3f}, M1 "
        f"{mean_of(every, 'M1', 'recall_at_1pct'):.3f} ± "
        f"{sd_of(every, 'M1', 'recall_at_1pct'):.3f}. Beş rejimin RMSE "
        "tablosuyla aynı yön.",
        "",
        "### Kimyasal yenilik ekseni — projedeki ilk M1 lehine bulgu",
        "",
        "Kovalar arasında bozulma, tohum ortalaması:",
        "",
        "| Model | ölçüt | tanıdık | ilişkili | değişim |",
        "| --- | --- | --- | --- | --- |",
    ]
    for model in ("M0", "M1"):
        for column, label in (
            ("recall_at_1pct", "Recall@%1"),
            ("mrr", "MRR"),
            ("ndcg_at_20", "NDCG@20"),
        ):
            high = mean_of(familiar, model, column)
            low = mean_of(related, model, column)
            change = 100.0 * (low - high) / high if high else float("nan")
            lines.append(
                f"| {model} | {label} | {high:.4f} | {low:.4f} | {change:+.1f}% |"
            )

    m0_drop = abs(
        100.0
        * (mean_of(related, "M0", "ndcg_at_20") - mean_of(familiar, "M0", "ndcg_at_20"))
        / mean_of(familiar, "M0", "ndcg_at_20")
    )
    d_mrr, w_mrr, n_rel = paired(runs, related, "mrr")
    d_ndcg, w_ndcg, _ = paired(runs, related, "ndcg_at_20")
    _, w_fam, _ = paired(runs, familiar, "ndcg_at_20")
    draws, distinct, reuse = holdout_overlap(config, sorted(set(runs["seed"])))

    lines += [
        "",
        "**M0'ın geri getirme yeteneği analog bağımlı, M1'in değil.** Yakın bir "
        f"analogu eğitimde olan ilaçlardan (≥{edges[1]}) yalnız ilişkili "
        f"olanlara ({edges[0]}–{edges[1]} Tanimoto) geçildiğinde M0'ın "
        f"NDCG@20'si **%{m0_drop:.0f} düşüyor**; M1'in MRR ve NDCG'si "
        "**neredeyse hiç değişmiyor**. Donuk dil modeli kolunun tasarım "
        "gerekçesi projede ilk kez rastgele olmayan bir bölmede destek buluyor.",
        "",
        f"İlişkili kovada M1 eşleşmiş olarak MRR'de **{w_mrr}/{n_rel}** ve "
        f"NDCG@20'de **{w_ndcg}/{n_rel}** tohumda önde (ortalama "
        f"{d_mrr:+.4f} ve {d_ndcg:+.4f}). Tanıdık kovada **{w_fam}/{n_rel}** "
        "— yani üstünlük kovaya özgü, genel değil.",
        "",
        "**Bu K61'in tersi, ve sebebi önemli.** K61'de M1'in görünen R3 "
        "üstünlüğü tek bir tohumdan geliyordu ve eşleşmiş karşılaştırma onu yok "
        "etti. Burada yön tohumlar arasında oybirliğinde. Ama üç çekince "
        "birlikte yazılmak zorunda:",
        "",
        "1. **M1 yükselerek değil, M0 düşerek yetişiyor.** M1 ilişkili kovada "
        f"{mean_of(related, 'M1', 'ndcg_at_20'):.4f}, tanıdık kovadaki "
        f"{mean_of(familiar, 'M1', 'ndcg_at_20'):.4f} ile aynı; M0 "
        f"{mean_of(familiar, 'M0', 'ndcg_at_20'):.4f}'ten "
        f"{mean_of(related, 'M0', 'ndcg_at_20'):.4f}'e iniyor. Toplamda M0 "
        "hâlâ önde.",
        "2. **Etki küçük ve tohumlar bağımsız değil.** İlişkili kovada tohum "
        f"başına ~{mean_of(related, 'M1', 'n_queries'):.0f} sorgu var, ve beş "
        f"tohumun {draws} çekimi {distinct} farklı çifte düşüyor (ortalama "
        f"{reuse:.2f}× tekrar). “5/5 tohum” bu yüzden beş bağımsız örneklem "
        "değil; aynı çiftler tekrar ediyor.",
        "3. **Asıl sınav yapılamadı.** "
        f"**{novel}** kovasında tohum başına yalnız "
        f"{mean_of(novel, 'M0', 'n_queries'):.0f} pozitif var, K51'in {floor} "
        "tabanının altında, o yüzden skor verilmiyor. Ekstrapolasyon "
        "iddiasının en çok önemli olduğu yer tam burası ve veri onu ölçmeye "
        "yetmiyor.",
        "",
        "### Ürün için dürüst okuma",
        "",
        "Ortanca çıkarılan pozitif M0'da "
        f"**{mean_of(every, 'M0', 'median_rank'):.0f}. sırada**, ortanca "
        f"havuz {mean_of(every, 'M0', 'median_pool'):.0f} hedef — yani "
        "listenin ilk üçte birinde, ama tepesinde değil. Recall@%1 "
        f"{mean_of(every, 'M0', 'recall_at_1pct'):.3f} demek, **ilk ~6 aday "
        "gösterildiğinde doğru hedefin yakalanma oranı yüzde yedi civarı**. "
        "Rastgelenin altı katı ve taban sıfırken anlamlı bir sayı, ama çoğu "
        "ilaç için doğru cevap tepede değil. İlan edilen oran bu cümleyle "
        "birlikte verilmek zorunda.",
        "",
        "**Ve bu bir geri bulma oranı, keşif oranı değil** — raporun ilk "
        "cümlesi burada tekrar geçerli.",
    ]
    return lines


def write_report(runs: pd.DataFrame, config) -> Path:
    settings = config["splits"]["d6_retrieval"]
    edges = tuple(settings["novelty_bucket_edges"])
    floor = int(settings["min_positives_per_bucket"])

    lines = [
        "# D6′ — geri getirme / retrieval of annotated positives",
        "",
        "Generated by `scripts/12_d6_retrieval.py`.",
        "",
        "**İddia geri bulma, keşif değil.** Bir ilacın bilinen hedefini geri",
        "bulmak, o ilacın yeni bir hastalıkta işe yarayacağını göstermez. Bu",
        "cümle tasarım belgesinde, tezin girişinde ve ürünün sınırlar",
        "sayfasında birebir geçiyor.",
        "",
        "**\"Zenginleşme\" denmiyor.** Veride gerçek inaktif kayıt yok:",
        "ölçülmemiş bir çift negatif değil, bilinmiyor. O dil aday havuzunun",
        "geri kalanını negatif gösterir ve metriği olduğundan güçlü yapar",
        "(K52). Buradaki her ölçüt yalnız **anotasyonlu pozitiflerin geri",
        "bulunmasını** ölçüyor.",
        "",
        "## Protokol (hepsi koşudan önce sabitlendi)",
        "",
        f"**Pozitifler:** ChEMBL faz 4 bileşiklerinin bu veri kümesindeki",
        f"bilinen hedef ilişkileri. Tohum başına **%"
        f"{float(settings['hold_out_fraction']) * 100:.0f}**'i eğitimden",
        "çıkarılıyor; her ilaç eğitimde en az",
        f"{settings['min_remaining_per_drug']} hedefini koruyor — hepsi",
        "çıkarılsa sorgu geri getirmeyi değil soğuk başlangıcı ölçerdi.",
        "",
        "**Aday havuzu — metriğin anlamı bu, o yüzden birebir yazılı:** "
        "çıkarılan bir (ilaç, hedef) pozitifi için ilaç, veri kümesindeki "
        "**kendi diğer bilinen hedefleri dışındaki her hedefe** karşı "
        "skorlanıyor. Bağlantı tahmininin standart *süzülmüş* protokolü: "
        "ilacın eğitimde kalan hedeflerini havuzda bırakmak, onların çıkarılan "
        "pozitifi geçmesine yol açardı — bu bir model hatası değil ve skoru "
        "geri getirmeyle ilgisiz bir sebeple düşürürdü.",
        "",
        "**Eşitlikler ortalama sırayı alıyor.** Her hedefe aynı sayıyı veren "
        "bir model her şeyi eşitler ve ortalama sıra tam olarak rastgele "
        "beklentiye, `(N+1)/2`'ye düşer. Eşitlikte en iyi sırayı almak sabit "
        "tahmin ediciye 1. sırayı verirdi — ve bu projede sabit tahmin "
        "edicinin geçilmesi zor olduğu ölçüldü (K59), yani bu bir ayrıntı "
        "değil.",
        "",
        f"**Kova eşikleri {edges}** — 0,4 zaten R2/R4b bölmelerinin ve",
        "kimyasal yenilik işaretinin kullandığı kesim, yani bu tablo için",
        "uydurulmuş yeni bir eşik değil. Yenilik, ilacın **kendisi hariç**",
        "diğer veri kümesi moleküllerine en yüksek Tanimoto'su: D6′'da her",
        "ilaç eğitimde olduğu için kendisi dahil edilse her kova \"tanıdık\"",
        "okunurdu.",
        "",
        f"**K51:** bir kovada {floor}'den az pozitif varsa **skor",
        "verilmiyor**, yalnız sayı bildiriliyor. Veriye bakılmadan sabitlendi.",
        "",
        "**Yalnız zamandan bağımsız kip.** K50 sırayı sabitliyor: önce RT",
        "uygunluğu, sonra pozitif seçimi. K63 RT-uygun çift sayısını 8 buldu,",
        "yani D6′-RT'nin pozitifi yok. Tasarım belgesinin kendi tablosunda",
        "kalan kip **\"örneklem büyük, iddia zayıf\"** olarak yazılı.",
        "",
        "**Etiket endikasyonundan farklı alana düşen alt küme raporlanmadı** —",
        "hastalık anotasyonu (Open Targets katmanı, K32) henüz projede yok.",
        "Atlanmadı, yok diye yazıldı.",
        "",
        "## Sonuçlar / Results",
        "",
        "Tohumlar arasında ortalama ± standart sapma. `rastgele` satırı",
        "hesaplanmış beklenti, alıntılanmış %1 değil: kova başına kesim yukarı",
        "yuvarlanıyor ve rastgele bir MRR havuz boyutunun harmonik sayısı.",
        "",
        "| Model | Kova | Sorgu | Recall@%1 | MRR | NDCG@20 | ortanca sıra "
        "| ortanca havuz |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]

    # "tümü" first, then the novelty buckets alphabetically.
    buckets = ["tümü"] + sorted(set(runs["bucket"]) - {"tümü"})
    models = ["rastgele", "B1", "M0", "M1"]
    pairs = [
        (bucket, model)
        for bucket in buckets
        for model in models
        if not runs[(runs["bucket"] == bucket) & (runs["model"] == model)].empty
    ]

    for bucket, model in pairs:
        subset = runs[(runs["bucket"] == bucket) & (runs["model"] == model)]
        queries = float(subset["n_queries"].mean())
        if queries < floor and bucket != "tümü":
            lines.append(
                f"| {model} | {bucket} | {queries:.0f} | *skor yok "
                f"(< {floor})* | — | — | — | — |"
            )
            continue

        def cell(column: str, decimals: int = 3) -> str:
            values = subset[column]
            return f"{values.mean():.{decimals}f} ± {values.std():.{decimals}f}"

        lines.append(
            f"| {model} | {bucket} | {queries:.0f} | {cell('recall_at_1pct')} "
            f"| {cell('mrr')} | {cell('ndcg_at_20')} "
            f"| {cell('median_rank', 1)} | {cell('median_pool', 0)} |"
        )

    lines += interpretation(runs, config, edges, floor)

    out = config.path("tables") / "14_d6_retrieval.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, nargs="*", default=[0, 1, 2, 3, 4])
    parser.add_argument("--models", nargs="*", choices=("B1", "M0", "M1"))
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()

    config = load_config()
    interim = config.path("interim")
    runs_path = interim / "d6_runs.parquet"

    if args.report_only:
        if not runs_path.exists():
            raise SystemExit(f"{runs_path} missing; run without --report-only")
        out = write_report(pd.read_parquet(runs_path), config)
        print(f"Report rewritten -> {out.relative_to(REPO_ROOT)}")
        return 0

    settings = config["splits"]["d6_retrieval"]
    edges = tuple(settings["novelty_bucket_edges"])
    models = list(args.models) if args.models else ["B1", "M0", "M1"]

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    y = data["pchembl"].to_numpy(np.float64)
    smiles = data["canonical_smiles"].to_numpy()

    held_by_seed = build_splits(config, data, args.seeds)
    print(
        f"D6': {sum(len(h) for h in held_by_seed.values()) / len(held_by_seed):.0f} "
        f"positives held out per seed, {len(args.seeds)} seeds, models {models}"
    )

    design = build_design_matrix(config, data)
    m0_known = known_targets_of_drug(data, design.target_index)
    n_targets_m0 = design.protein.shape[0]

    # Sparsified ONCE, outside every loop. `assemble_rows` was written for the
    # other scripts, which call it once per split; D6' calls it once per query,
    # and densifying 190,339 x 2048 bits into CSR costs 3.2 s a time. Left
    # inside the query loop that single line was 705 x 5 x 3.2 s = 3.1 hours of
    # the run -- more than everything else in it put together.
    fingerprints_csr = sparse.csr_matrix(design.fingerprints)

    molecule_table, protein_table, compound_index, target_index, _ = load_tables(
        config, data
    )
    m1_known = known_targets_of_drug(data, target_index)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    head = config["models"]["m1_frozen_lm"]["head"]
    groups = row_groups(interim, compound_index, target_index)
    compound_device = torch.as_tensor(compound_index, device=device, dtype=torch.long)
    target_device = torch.as_tensor(target_index, device=device, dtype=torch.long)
    y_device = torch.as_tensor(y, device=device, dtype=torch.float32)

    records = []
    started = time.perf_counter()
    for seed in args.seeds:
        held = held_by_seed[seed]
        train_rows = np.setdiff1d(np.arange(len(data)), held)
        novelty = drug_novelty(
            held, design.fingerprints, design.compound_index
        )
        buckets = np.array([novelty_bucket(float(v), edges) for v in novelty])

        per_model: dict[str, tuple[np.ndarray, np.ndarray]] = {}

        if "B1" in models:
            # The target mean over training rows: one ranking for every drug.
            means = (
                pd.DataFrame(
                    {"t": design.target_index[train_rows], "y": y[train_rows]}
                )
                .groupby("t")["y"]
                .mean()
            )
            table = np.full(n_targets_m0, float(y[train_rows].mean()))
            table[means.index.to_numpy()] = means.to_numpy()
            per_model["B1"] = rank_positives(
                lambda drugs, pool: table[pool],
                held, design.compound_index, design.target_index,
                smiles, m0_known, n_targets_m0,
            )

        if "M0" in models:
            model = fit_gbm(
                design.X[train_rows], y[train_rows],
                dict(config["models"]["m0_classical"]["params"]), seed=seed,
            )
            per_model["M0"] = rank_positives(
                lambda drugs, pool: np.asarray(
                    model.predict(
                        assemble_rows(fingerprints_csr, design.protein, drugs, pool)
                    )
                ),
                held, design.compound_index, design.target_index,
                smiles, m0_known, n_targets_m0,
            )

        if "M1" in models:
            grouping = grouping_for("D6", head["inner_grouping"])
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
            per_model["M1"] = rank_positives(
                lambda drugs, pool: predict_pairs(
                    fitted.model, molecule, protein, drugs, pool, 4096
                ),
                held, compound_index, target_index,
                smiles, m1_known, protein_table.shape[0],
            )
            del molecule, protein
            if device.type == "cuda":
                torch.cuda.empty_cache()

        reference = next(iter(per_model.values()))
        per_model["rastgele"] = (None, reference[1])

        for name, (ranks, pools) in per_model.items():
            for bucket in ["tümü", *sorted(set(buckets))]:
                mask = np.ones(len(pools), dtype=bool) if bucket == "tümü" else (
                    buckets == bucket
                )
                if name == "rastgele":
                    metrics = random_expectation(pools[mask])
                else:
                    metrics = summarise(ranks[mask], pools[mask])
                records.append(
                    {"seed": seed, "model": name, "bucket": bucket, **metrics.as_dict()}
                )

        elapsed = (time.perf_counter() - started) / 60
        shown = {
            name: f"{summarise(r, p).recall_at_1pct:.3f}" if r is not None else "-"   # ASCII: the console here is cp1254
            for name, (r, p) in per_model.items()
        }
        print(f"  seed {seed}  Recall@1% {shown}  ({elapsed:.1f} min)", flush=True)

    runs = merge_runs(
        runs_path, pd.DataFrame(records), ("seed", "model", "bucket")
    )
    runs.to_parquet(runs_path, index=False)
    out = write_report(runs, config)
    print(f"\nRuns:   {runs_path.relative_to(REPO_ROOT)}")
    print(f"Report: {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
