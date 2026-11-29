"""RT: build the temporal split from pre-deduplication activity records.

    .venv/Scripts/python.exe -I scripts/11_rt_split.py
    .venv/Scripts/python.exe -I scripts/11_rt_split.py --report-only

Writes `data/splits/RT_seed{0..4}.parquet` in the same `(row, fold)` shape as
every other regime, so `07_baselines.py`, `08_m0.py`, `09_m1.py` and
`10_diagnostics.py` can score it without a line of change.

**Why the pre-deduplication records.** Standardisation takes the median of a
pair's repeated measurements, so a row of `dataset.parquet` has no date. The
year lives on the document a raw activity record is attached to, which means
RT has to be assembled from `activities.parquet` and the ChEMBL document
table, then mapped back onto the deduplicated rows.

**The five seed files are identical.** A temporal split has no randomness to
reseed. They exist so the five model seeds still vary the *model's* own
randomness -- which is then what the error bars describe, unlike every other
regime in this project, where the spread across seeds describes the split.
Stated here, in the config, and in the report, because a reader who assumes
the usual meaning would read the RT spread as split variation.

The cutoff year is `splits.rt_temporal.cutoff_year`, fixed before any count
was computed on this dataset and not revised afterwards.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.config import REPO_ROOT, load_config  # noqa: E402
from dti.temporal import (  # noqa: E402
    UNKNOWN_YEAR,
    first_reporting_year,
    pairs_removed_by_leakage_control,
    temporal_split,
)


def document_years(db_path: Path, activity_ids: np.ndarray) -> pd.DataFrame:
    """`(activity_id, year)` for the given activities, straight from ChEMBL.

    The ids go into a temporary table and the join happens in SQLite rather
    than pulling the whole activity table into pandas: the full join is tens of
    millions of rows, of which we want 740 thousand.
    """
    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as con:
        con.execute("CREATE TEMP TABLE wanted (activity_id INTEGER PRIMARY KEY)")
        con.executemany(
            "INSERT OR IGNORE INTO wanted VALUES (?)",
            ((int(i),) for i in activity_ids),
        )
        years = pd.read_sql_query(
            """
            SELECT w.activity_id, d.year
            FROM wanted w
            JOIN activities act ON act.activity_id = w.activity_id
            LEFT JOIN docs d    ON d.doc_id        = act.doc_id
            """,
            con,
        )
    return years


# Below this many test pairs, RT is not scored -- the number is reported and
# the cutoff is NOT moved. Fixed in advance, same logic as r4b_min_test_records.
MIN_TEST_PAIRS = 200


def tr(number: int | float, decimals: int = 0) -> str:
    """Turkish number formatting for prose: dots group, comma separates.

    The generated tables elsewhere in this project keep machine formatting
    (`0.849`), but this section is prose and reads as Turkish text, where
    `22.994.980` and `%67,6` are the correct forms.
    """
    formatted = f"{number:,.{decimals}f}"
    # A simultaneous mapping, so the two separators cannot overwrite each
    # other the way two sequential replaces would.
    return formatted.translate(str.maketrans({",": ".", ".": ","}))


def domain_coverage_diagnosis(db_path: Path, cutoff_year: int) -> dict:
    """Why the RT test window is empty, computed rather than asserted.

    `predicted_binding_domains` is not regenerated for ChEMBL's newest
    records: its highest `activity_id` sits well below the activity table's.
    Everything past that frontier has no domain assignment, so the project's
    binding-domain protein representation (K15) silently removes it -- and
    that is where the post-cutoff data lives.

    The last number is the one that matters: records published after the
    cutoff that pass every filter this project applies *except* the domain
    requirement. It is a lower bound, because activities below the frontier
    can lack a domain too.
    """
    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as con:
        frontier = con.execute(
            "SELECT MAX(activity_id) FROM predicted_binding_domains"
        ).fetchone()[0]
        newest_activity = con.execute(
            "SELECT MAX(activity_id) FROM activities"
        ).fetchone()[0]
        beyond = pd.read_sql_query(
            """
            SELECT d.year, COUNT(*) AS n
            FROM activities act
            JOIN docs d ON d.doc_id = act.doc_id
            WHERE act.activity_id > ? AND d.year IS NOT NULL
            GROUP BY d.year
            """,
            con,
            params=(frontier,),
        )
        eligible = pd.read_sql_query(
            """
            SELECT d.year, COUNT(*) AS n
            FROM activities act
            JOIN assays a             ON a.assay_id = act.assay_id
            JOIN target_dictionary td ON td.tid     = a.tid
            JOIN docs d               ON d.doc_id   = act.doc_id
            WHERE act.activity_id > ?
              AND td.target_type = 'SINGLE PROTEIN'
              AND td.organism    = 'Homo sapiens'
              AND act.pchembl_value IS NOT NULL
              AND a.confidence_score >= :score
              AND d.year > :cutoff
            GROUP BY d.year
            """.replace(":score", "9").replace(":cutoff", str(cutoff_year)),
            con,
            params=(frontier,),
        )
    return {
        "ppdm_max_activity_id": int(frontier),
        "max_activity_id": int(newest_activity),
        "n_beyond_frontier": int(beyond["n"].sum()),
        "share_beyond_frontier_recent": float(
            beyond.loc[beyond["year"] >= cutoff_year, "n"].sum() / beyond["n"].sum()
        ),
        "n_eligible_but_undomained": int(eligible["n"].sum()),
        "eligible_by_year": {
            int(y): int(n) for y, n in zip(eligible["year"], eligible["n"])
        },
    }


def pair_keys(frame: pd.DataFrame) -> pd.Series:
    """The dataset's pair identity: target plus standardised molecule.

    Not `molregno`: standardisation collapses salts and tautomers onto one
    canonical SMILES, so several molregnos can be the same molecule as far as
    the model is concerned. Dating by molregno would give one physical pair two
    different first-reporting years.
    """
    return frame["tid"].astype(str) + "|" + frame["canonical_smiles"]


def rt_blocked_section(
    summary: dict, year_table: pd.DataFrame, diagnosis: dict, cutoff: int
) -> list[str]:
    """The finding: the test window is empty, and the cutoff is not the reason."""
    known = year_table[year_table["year"] != UNKNOWN_YEAR]
    by_year = known["year"].value_counts().sort_index()
    recent = {int(y): int(n) for y, n in by_year.items() if y >= cutoff}
    eligible = diagnosis["eligible_by_year"]

    lines = [
        "",
        "## ⚠️ RT'nin test penceresi boş — doğrulaması değil",
        "",
        f"Test kümesinde **{summary['n_pairs_test']} çift** var, yani RT'nin",
        "**test** katmanı puanlanamaz. Önceden yazılan kural bu durumda ne",
        "yapılacağını söylüyordu: *\"Çok az çift kalırsa bulgu 'RT güçsüz'",
        "olur ve öyle raporlanır — sayı iyi görünene kadar kesimi oynatmak",
        "E3/K31'in tam olarak yasakladığı manevra.\"* Kesim değiştirilmedi.",
        "",
        "**Doğrulama katmanı ise sağlam ve kullanılabilir.** Eğitim 1976–2016,",
        f"doğrulama 2017–2021, **{tr(summary['n_rows_val'])} satır** — gerçek",
        "bir beş yıllık zamansal tutma kümesi, ve aynı çift düzeyi sızıntı",
        "kontrolüyle: foldlar çiftin *ilk* raporlama yılına göre atandığı için",
        "2010'da raporlanıp 2019'da yeniden ölçülen bir çift eğitimde kalıyor,",
        "doğrulamaya sızamıyor. Yani **RT bu projede ölçülebilir** — bu",
        "aşamada her rejim gibi doğrulama üzerinden (test kümesi kilitli).",
        "Eksik olan, kilidin açıldığı gün RT'nin verebileceği son sayı.",
        "",
        "**Test penceresinin boş olmasının sebebi kesim yılı değil.** Veri",
        "kümesinin çiftleri 2021'de bitiyor:",
    ]
    lines += [
        "",
        "| İlk raporlama yılı | Çift |",
        "| --- | --- |",
    ] + [f"| {year} | {tr(count)} |" for year, count in sorted(recent.items())]

    lines += [
        "",
        "**Sebep bağlanma alanı gereksinimi.** ChEMBL 37'nin",
        "`predicted_binding_domains` tablosu en yeni kayıtlar için yeniden",
        f"üretilmiyor: en yüksek `activity_id`'si "
        f"**{tr(diagnosis['ppdm_max_activity_id'])}**,",
        f"oysa `activities` tablosu **{tr(diagnosis['max_activity_id'])}**'e kadar",
        f"gidiyor. Bu sınırın ötesinde "
        f"**{tr(diagnosis['n_beyond_frontier'])}** kayıt",
        f"var ve bunların "
        f"**%{tr(100 * diagnosis['share_beyond_frontier_recent'], 1)}**'ı",
        f"{cutoff} ya da sonrası. Hiçbirinin alan eşlemesi yok, yani K15'te",
        "ölçümle kapatılan bağlanma alanı temsili bunları sessizce süzüyor —",
        "ve RT'nin test penceresinin bulunduğu yer tam olarak orası.",
        "",
        f"**En az {tr(diagnosis['n_eligible_but_undomained'])} kayıt**, bu projenin",
        "uyguladığı diğer **bütün** süzgeçleri geçiyor (insan tek protein,",
        "pChEMBL var, güven skoru ≥ 9) ve yalnızca alan gereksinimi yüzünden",
        "düşüyor:",
        "",
        "| Yıl | Süzgeçleri geçen ama alansız kayıt |",
        "| --- | --- |",
    ] + [f"| {year} | {tr(count)} |" for year, count in sorted(eligible.items())]

    lines += [
        "",
        "\"En az\", çünkü sınırın altındaki kayıtların da bir kısmı alansız.",
        "",
        "### Bunun ürüne etkisi",
        "",
        "Tasarım belgesi RT'yi **birincil** bölme yapıyor ve ürünün ilan",
        "edilen isabet oranının buradan çıkacağını yazıyor. Doğrulama",
        "üzerinden bir RT sayısı verilebilir ve verilecek; ama **kilitli test",
        "kümesinden çıkacak sayı mevcut temsille üretilemez**, çünkü o",
        "pencerede veri yok. İlan edilen isabet oranı doğrulama üzerinden",
        "kurulursa, o sayının bir kez açılan test kümesinden değil, model",
        "seçimine açık bir katmandan geldiği yazılmak zorunda.",
        "",
        "Üç yol var ve seçim kullanıcıya ait:",
        "",
        "| Yol | Ne demek | Maliyet |",
        "| --- | --- | --- |",
        "| **(a) RT'yi doğrulamada bırak** | Zamansal sayı var, ama kilitli "
        "testten gelmiyor; bu, sayının yanında yazılır | Sıfır |",
        "| **(b) Alan sınırlarını UniProt/InterPro'dan al** | Bağlanma alanı "
        "temsili korunur, yeni kayıtlar geri gelir | 2. aşamadan itibaren "
        "yeniden koşmak; `human_targets.fasta` zaten diskte |",
        "| **(c) Tam diziye dön** | K15'i ölçümle kapatılmış hâlinden geri "
        "almak | Temsil kararını tersine çevirmek |",
        "",
        "**(b) en çekicisi:** kaybedilen şey ChEMBL'in alan *tablosunun*",
        "güncelliği, alan temsilinin kendisi değil. UniProt'tan türetilen alan",
        "sınırları aynı temsili verir ve zamansal kapsamı geri getirir.",
        "",
        "RT dosyaları (`RT_seed0..4.parquet`) yazıldı ve diğer bütün rejimler",
        "gibi `07_baselines.py`, `08_m0.py`, `09_m1.py` ve",
        "`10_diagnostics.py` tarafından puanlanıyor. Bölme kodu, sızıntı",
        "kontrolü ve testleri çalışıyor ve doğru; eksik olan yalnızca test",
        "penceresindeki veri.",
    ]
    return lines


def write_report(
    summary: dict,
    year_table: pd.DataFrame,
    diagnosis: dict | None,
    config,
) -> Path:
    settings = config["splits"]["rt_temporal"]
    cutoff = settings["cutoff_year"]
    lines = [
        "# RT — zamansal bölme / the temporal split",
        "",
        "Generated by `scripts/11_rt_split.py`.",
        "",
        f"**Kesim yılı {cutoff}.** Eğitim {cutoff} ve öncesinde ilk kez",
        f"kamuya açılmış çiftlerden, test {cutoff + 1} ve sonrasında ilk kez",
        "kamuya açılmış çiftlerden.",
        "",
        "**Kesim yılı bu veri kümesi üzerinde hiçbir sayı hesaplanmadan önce",
        "sabitlendi** ve sonradan değiştirilmedi. Gerekçe, alt kümemizin değil",
        "sürümün bir özelliğinden alındı: ChEMBL 37'nin `docs.year` alanı",
        f"1974–2025 arası, yani {cutoff} kesimi dört yıllık bir test penceresi",
        "bırakıyor. Tek yıllık bir pencere sonucu o yılın yayın karmasına",
        "bağlardı.",
        "",
        "## Tarih alanı ne söylüyor",
        "",
        "ChEMBL'in verdiği yıl, deneyin yapıldığı yıl değil, kaydın bağlı",
        "olduğu **dokümanın yayın yılı**. Bu yüzden ölçüt \"ilk kamuya açık",
        "raporlama\" diye adlandırılıyor, \"ilk ölçüm tarihi\" denmiyor.",
        "Ölçümle yayın arasındaki gecikme bu veriyle görünmüyor, yani RT",
        "gerçek zaman sırasını **yaklaşık** olarak temsil ediyor.",
        "",
        "## Zorunlu sızıntı kontrolü (K42)",
        "",
        "Zamansal bölmenin tek ciddi açığı, aynı çiftin iki dönemde de",
        "ölçülmüş olabilmesi. 2019'da raporlanıp 2023'te yeniden ölçülen bir",
        "çift, modelin bulacağı yeni bir etkileşim değil — **zaten gördüğü bir",
        "değerin yeni tarihli hâli.** O yüzden kural \"kesimden sonraki",
        "kayıtlarla test et\" değil, **\"ilk kamuya açık raporlaması kesimden",
        "sonra olan çiftlerle test et\"**.",
        "",
        "| | Çift sayısı |",
        "| --- | --- |",
        f"| Toplam çift | {tr(summary['n_pairs_total'])} |",
        f"| Test (ilk raporlama > {cutoff}) | **{tr(summary['n_pairs_test'])}** |",
        f"| Sızıntı kontrolünün testten çıkardığı | "
        f"**{tr(summary['n_pairs_removed_by_leakage_control'])}** |",
        f"| Kullanılabilir yılı olmayan (eğitime) | "
        f"{tr(summary['n_pairs_unknown_year'])} |",
        "",
        "Çıkarılan çiftler, kesimden sonra **ölçümü olan** ama ilk raporlaması",
        "kesimden önce olan çiftler. Bu sayı fold sayılarından türetilemez, o",
        "yüzden ayrıca hesaplanıyor: kontrolün kapattığı açığın büyüklüğü bu.",
        "Kontrol olmadan RT skoru rastgele bölmeden **daha iyimser** bile",
        "çıkabilirdi, yani düzeltilmemiş hâli bölmeyi hiç eklememekten kötü.",
        "",
        "## Satır sayıları / Row counts",
        "",
        "| Fold | Satır | Pay |",
        "| --- | --- | --- |",
    ]
    total_rows = sum(summary[f"n_rows_{f}"] for f in ("train", "val", "test"))
    for name in ("train", "val", "test"):
        n = summary[f"n_rows_{name}"]
        lines.append(f"| {name} | {tr(n)} | %{tr(100 * n / total_rows, 1)} |")

    lines += [
        "",
        "Doğrulama kümesi, eğitim döneminin **en yeni yılları** — ikinci bir",
        "zamansal kesim, yani sıra train < val < test. Rastgele bir doğrulama",
        "kümesi eğitim döneminin tamamından çekilirdi ve zamansal hiçbir şey",
        "ölçmezdi. Yıllar bölünemediği için gerçekleşen pay yaklaşık.",
        "",
        "## Tohumlar hakkında uyarı",
        "",
        f"**{settings['n_seed_copies']} tohum dosyası birbirinin aynısı.**",
        "Zamansal bölmede yeniden tohumlanacak rastgelelik yok. Dosyalar, beş",
        "model tohumunun **modelin kendi** rastgeleliğini değiştirmeye devam",
        "etmesi için var — yani RT'de tohumlar arası yayılım *modelin*",
        "varyansını ölçüyor. Bu projedeki diğer bütün rejimlerde o yayılım",
        "*bölmenin* varyansını ölçüyor, o yüzden RT sayıları o alışkanlıkla",
        "okunmamalı.",
        "",
        "## Yıl dağılımı / Year distribution",
        "",
        "| Fold | En erken | Ortanca | En geç | Çift |",
        "| --- | --- | --- | --- | --- |",
    ]
    for name in ("train", "val", "test"):
        subset = year_table[
            (year_table["fold"] == name) & (year_table["year"] != UNKNOWN_YEAR)
        ]["year"]
        if subset.empty:
            lines.append(f"| {name} | — | — | — | 0 |")
            continue
        lines.append(
            f"| {name} | {int(subset.min())} | {int(subset.median())} "
            f"| {int(subset.max())} | {tr(len(subset))} |"
        )

    if diagnosis is not None:
        lines += rt_blocked_section(summary, year_table, diagnosis, cutoff)

    out = config.path("tables") / "13_rt_split.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()

    config = load_config()
    interim = config.path("interim")
    settings = config["splits"]["rt_temporal"]
    cutoff = int(settings["cutoff_year"])
    summary_path = interim / "rt_summary.parquet"
    years_path = interim / "rt_pair_years.parquet"

    if args.report_only:
        if not summary_path.exists():
            raise SystemExit(f"{summary_path} missing; run without --report-only")
        summary = pd.read_parquet(summary_path).iloc[0].to_dict()
        diagnosis_path = interim / "rt_domain_diagnosis.json"
        diagnosis = (
            json.loads(diagnosis_path.read_text(encoding="utf-8"))
            if diagnosis_path.exists()
            else None
        )
        if diagnosis is not None:
            diagnosis["eligible_by_year"] = {
                int(k): v for k, v in diagnosis["eligible_by_year"].items()
            }
        out = write_report(summary, pd.read_parquet(years_path), diagnosis, config)
        print(f"Report rewritten -> {out.relative_to(REPO_ROOT)}")
        return 0

    data = pd.read_parquet(config.path("processed") / "dataset.parquet")
    activities = pd.read_parquet(interim / "activities.parquet")
    compounds = pd.read_parquet(interim / "compounds_standardised.parquet")

    print(f"Cutoff year {cutoff} (fixed in advance; not revised)")
    print(f"  {len(activities):,} pre-dedup activity records")

    db = config.path("chembl_sqlite")
    if not db.exists():
        raise SystemExit(f"{db} not found; RT needs the ChEMBL database")
    years = document_years(db, activities["activity_id"].to_numpy())
    known = int(years["year"].notna().sum())
    print(
        f"  {known:,} records dated, {len(years) - known:,} without a usable year"
    )

    records = activities.merge(years, on="activity_id", how="left").merge(
        compounds[["molregno", "canonical_smiles"]], on="molregno", how="left"
    )
    records = records[records["canonical_smiles"].notna()]
    record_pairs = pair_keys(records)

    first_year = first_reporting_year(record_pairs, records["year"])
    removed = pairs_removed_by_leakage_control(
        record_pairs, records["year"], cutoff
    )

    row_pairs = pair_keys(data).to_numpy()
    split = temporal_split(
        row_pairs, first_year, cutoff, float(settings["val_fraction_of_train"])
    )
    split.n_pairs_removed_by_leakage_control = removed

    print(
        f"  pairs: {split.n_pairs_total:,} total, {split.n_pairs_test:,} in test, "
        f"{removed:,} removed by the leakage control, "
        f"{split.n_pairs_unknown_year:,} undated"
    )
    print(f"  rows: {split.n_rows}")
    if split.val_years:
        print(f"  validation years: {split.val_years[0]}-{split.val_years[1]}")

    splits_dir = config.path("splits")
    splits_dir.mkdir(parents=True, exist_ok=True)
    folds = pd.DataFrame({"row": np.arange(len(data)), "fold": split.fold})
    for seed in range(int(settings["n_seed_copies"])):
        folds.to_parquet(splits_dir / f"RT_seed{seed}.parquet", index=False)
    print(f"  wrote RT_seed0..{int(settings['n_seed_copies']) - 1}.parquet")

    # Per dataset row, for RT's temporal inner split in 09_m1.py. Saved here
    # rather than recomputed there: the year a row is split by must be the same
    # year it was assigned its fold by.
    row_years = (
        pd.Series(row_pairs).map(first_year.to_dict()).fillna(UNKNOWN_YEAR)
    ).to_numpy(np.int64)
    np.save(interim / "rt_row_years.npy", row_years)

    pd.DataFrame([split.as_dict()]).to_parquet(summary_path, index=False)
    year_table = pd.DataFrame(
        {
            "pair": row_pairs,
            "fold": split.fold,
            "year": pd.Series(row_pairs).map(first_year.to_dict()).fillna(UNKNOWN_YEAR),
        }
    ).drop_duplicates("pair")
    year_table.to_parquet(years_path, index=False)

    diagnosis = None
    if split.n_pairs_test < MIN_TEST_PAIRS:
        print(
            f"  only {split.n_pairs_test} test pairs (< {MIN_TEST_PAIRS}); "
            "diagnosing why rather than moving the cutoff"
        )
        diagnosis = domain_coverage_diagnosis(db, cutoff)
        (interim / "rt_domain_diagnosis.json").write_text(
            json.dumps(diagnosis, indent=2), encoding="utf-8"
        )
        print(
            f"  binding-domain table stops at activity_id "
            f"{diagnosis['ppdm_max_activity_id']:,} of "
            f"{diagnosis['max_activity_id']:,}; "
            f"{diagnosis['n_eligible_but_undomained']:,} post-cutoff records "
            "pass every other filter"
        )

    out = write_report(split.as_dict(), year_table, diagnosis, config)
    print(f"\nReport: {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
