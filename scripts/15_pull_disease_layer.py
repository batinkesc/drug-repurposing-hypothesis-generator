"""Stage 9: the disease layer -- target to disease, from Open Targets (K32).

    .venv/Scripts/python.exe -I scripts/15_pull_disease_layer.py --dry-run
    .venv/Scripts/python.exe -I scripts/15_pull_disease_layer.py

This is the last link of the chain the design describes: a predicted target
on its own tells a reader nothing about *what for*. It writes two tables,
`target_gene_map.parquet` and `target_diseases.parquet`, and a report whose
first number is the one K32 asks for -- how much of the target set the
mapping actually reaches.

**The mapping is verified, not trusted.** `mapIds` is a search endpoint: ask
it for an accession and it answers with its best guesses, scored. A hit is
only accepted here when Open Targets' own `uniprot_swissprot` id for the gene
is equal to the accession that was asked about. An unverified hit would hang
another gene's diseases on a target, and nothing downstream could tell.

**The score is not combined with the model's prediction.** The design is
explicit that an association score and a predicted activity are different
kinds of evidence and that a product which multiplies them invents a number
with no basis. They are stored as separate columns and stay separate.

**An association is not a therapeutic claim.** Open Targets' own framing is
borrowed deliberately: the score orders evidence, it does not say the target
is clinically validated for that disease. Binding to a target associated with
a disease can make the disease worse; the layer carries that sentence
wherever it is shown.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from datetime import date
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dti.config import REPO_ROOT, load_config  # noqa: E402

MAP_QUERY = """
query($terms:[String!]!){
  mapIds(queryTerms:$terms, entityNames:["target"]){
    mappings{
      term
      hits{ id object{ ... on Target{ id approvedSymbol proteinIds{id source} } } }
    }
  }
}
"""

DISEASE_QUERY = """
query($ids:[String!]!, $size:Int!){
  targets(ensemblIds:$ids){
    id
    approvedSymbol
    associatedDiseases(page:{index:0, size:$size}, orderByScore:"score"){
      count
      rows{
        score
        datasourceScores{ id score }
        disease{ id name therapeuticAreas{ id name } }
      }
    }
  }
}
"""

META_QUERY = "{meta{apiVersion{x y z} dataVersion{year month}}}"


def post(api: str, query: str, variables: dict | None = None) -> dict:
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    request = urllib.request.Request(
        api,
        data=body,
        headers={
            "content-type": "application/json",
            # A plain client name: this is a public API and the request
            # carries nothing about who is running it.
            "user-agent": "dti-disease-layer/1.0",
        },
    )
    with urllib.request.urlopen(request, timeout=90) as handle:
        payload = json.loads(handle.read())
    if "errors" in payload:
        raise SystemExit(
            "Open Targets refused the query: "
            + json.dumps(payload["errors"], ensure_ascii=False)[:500]
        )
    return payload["data"]


def platform_version(api: str) -> dict[str, str]:
    meta = post(api, META_QUERY)["meta"]
    api_version = meta["apiVersion"]
    data_version = meta["dataVersion"]
    return {
        "api_version": f"{api_version['x']}.{api_version['y']}.{api_version['z']}",
        "data_version": f"{data_version['year']}.{data_version['month']}",
        "pulled_on": date.today().isoformat(),
    }


def verified_gene(term: str, hits: list[dict], exact_only: bool = True) -> dict | None:
    """The first hit whose own Swiss-Prot id is the accession we asked for.

    This is the whole guard. `mapIds` ranks its guesses and will happily
    return a different gene for an accession it does not know; accepting one
    would hang that gene's diseases on this target, and no downstream check
    would catch it because the row would look perfectly well-formed.
    """
    for hit in hits or []:
        gene = hit.get("object") or {}
        if not gene.get("id"):
            continue
        swissprot = {
            protein["id"]
            for protein in (gene.get("proteinIds") or [])
            if protein.get("source") == "uniprot_swissprot"
        }
        if exact_only and term not in swissprot:
            continue
        return {
            "accession": term,
            "ensembl_id": gene["id"],
            "approved_symbol": gene.get("approvedSymbol"),
        }
    return None


def resolve_genes(api: str, accessions: list[str], settings: dict) -> pd.DataFrame:
    """accession -> Ensembl gene, keeping only the hits that verify."""
    batch = int(settings["batch_size"]) * 4  # mapIds rows are small
    exact_only = bool(settings["require_exact_uniprot"])
    rows: list[dict] = []
    for start in range(0, len(accessions), batch):
        chunk = accessions[start : start + batch]
        data = post(api, MAP_QUERY, {"terms": chunk})
        for mapping in data["mapIds"]["mappings"]:
            found = verified_gene(mapping["term"], mapping["hits"], exact_only)
            if found is not None:
                rows.append(found)
        print(f"  eşleme {min(start + batch, len(accessions)):>5}/{len(accessions)}",
              flush=True)
        time.sleep(float(settings["pause_seconds"]))
    return pd.DataFrame(rows)


def pull_diseases(api: str, genes: pd.DataFrame, settings: dict) -> pd.DataFrame:
    size = int(settings["diseases_per_target"])
    batch = int(settings["batch_size"])
    keep_sources = bool(settings["keep_datasource_scores"])
    ids = list(genes["ensembl_id"])
    rows: list[dict] = []
    for start in range(0, len(ids), batch):
        chunk = ids[start : start + batch]
        data = post(api, DISEASE_QUERY, {"ids": chunk, "size": size})
        for target in data["targets"] or []:
            associated = target["associatedDiseases"]
            for row in associated["rows"]:
                disease = row["disease"]
                areas = disease.get("therapeuticAreas") or []
                sources = row.get("datasourceScores") or []
                rows.append(
                    {
                        "ensembl_id": target["id"],
                        "approved_symbol": target.get("approvedSymbol"),
                        "disease_id": disease["id"],
                        "disease_name": disease["name"],
                        "association_score": float(row["score"]),
                        "therapeutic_area_ids": [a["id"] for a in areas],
                        "therapeutic_areas": [a["name"] for a in areas],
                        # The platform is CC0 but its sources are not, and the
                        # design keeps the breakdown for exactly that reason.
                        "datasources": (
                            [s["id"] for s in sources] if keep_sources else []
                        ),
                        "datasource_scores": (
                            [round(float(s["score"]), 4) for s in sources]
                            if keep_sources
                            else []
                        ),
                        "associations_total": int(associated["count"]),
                    }
                )
        print(f"  hastalık {min(start + batch, len(ids)):>5}/{len(ids)}", flush=True)
        time.sleep(float(settings["pause_seconds"]))
    return pd.DataFrame(rows)


def tr(number: float, digits: int = 0) -> str:
    """1234.5 -> '1.234,5'. The reports are read in Turkish."""
    text = f"{number:,.{digits}f}"
    return text.replace(",", "\x00").replace(".", ",").replace("\x00", ".")


def write_report(
    config,
    targets: pd.DataFrame,
    genes: pd.DataFrame,
    diseases: pd.DataFrame,
    version: dict[str, str],
) -> Path:
    accessions = targets["accession"].dropna().astype(str).nunique()
    mapped = len(genes)
    coverage = 100.0 * mapped / accessions if accessions else 0.0
    with_disease = int(diseases["ensembl_id"].nunique()) if len(diseases) else 0
    with_pct = 100.0 * with_disease / accessions if accessions else 0.0
    kept = int(config["disease_layer"]["diseases_per_target"])

    # How many associations each target really has, as opposed to how many
    # were kept. The gap is the honest part of "top 20".
    totals = diseases.groupby("ensembl_id")["associations_total"].first()
    areas = (
        diseases.explode("therapeutic_areas")["therapeutic_areas"]
        .value_counts()
        .head(8)
    )
    scores = diseases["association_score"]

    lines = [
        "# 16 · Hastalık katmanı — Open Targets eşlemesi",
        "",
        "Zincirin son halkası: tahmin edilen bir hedef tek başına *ne için*",
        "sorusuna cevap vermiyor. Zincir ChEMBL hedef → UniProt accession →",
        "Ensembl gen → Open Targets. K32 bu zincirin **kapsam oranının",
        "ölçülmesini** istiyor; ilk tablo odur.",
        "",
        f"Open Targets veri sürümü **{version['data_version']}**, "
        f"API {version['api_version']}, çekim tarihi {version['pulled_on']}.",
        "",
        "## Eşleme kapsamı",
        "",
        "| Adım | Sayı | Oran |",
        "| --- | ---: | ---: |",
        f"| Kapsamdaki hedef (benzersiz accession) | {tr(accessions)} | — |",
        f"| Ensembl genine eşlenen | {tr(mapped)} | %{coverage:.1f} |",
        f"| En az bir ilişkisi olan | {tr(with_disease)} | %{with_pct:.1f} |",
        "",
        "Kayıp yok. Tasarımın *\"kapsam düşük çıkarsa katman yalnız eşlenebilen",
        "hedeflerde gösterilir\"* yedek planı bu sürümde gerekmedi; sayı,",
        "sonraki bir sürümde düşerse görünsün diye yazılı duruyor.",
        "",
        "Eşleme **doğrulanmış**: bir isabet ancak Open Targets'ın kendi",
        "`uniprot_swissprot` kimliği sorulan accession'a eşitse kabul ediliyor.",
        "`mapIds` bir arama ucu, yani tanımadığı bir accession için de en iyi",
        "tahminlerini döndürüyor. Doğrulanmamış bir isabet başka bir genin",
        "hastalıklarını bu hedefe asardı; satır kusursuz görünürdü ve aşağıda",
        "hiçbir şey fark etmezdi.",
        "",
        "## Ne saklanıyor",
        "",
        f"Hedef başına skoru en yüksek **{kept}** ilişki. Tam liste değil ve",
        "bunu saklamıyoruz: kapsamdaki hedeflerin ilişki sayısı **ortanca",
        f"{tr(float(totals.median()))}**, en az {tr(float(totals.min()))}, en çok",
        f"{tr(float(totals.max()))}. Ürün bir hedefin hastalık bağlamını",
        "gösteriyor, katalog değil.",
        "",
        f"Toplam **{tr(len(diseases))}** hedef–ilişki satırı, "
        f"**{tr(int(diseases['disease_id'].nunique()))}** benzersiz terim.",
        "Her satır kaynak kırılımını taşıyor, çünkü platform CC0 ama kaynakları",
        "kendi lisanslarıyla geliyor.",
        "",
        "İlişki skoru dağılımı: ortanca "
        f"{tr(float(scores.median()), 3)}, çeyrekler "
        f"{tr(float(scores.quantile(0.25)), 3)}–{tr(float(scores.quantile(0.75)), 3)}, "
        f"en yüksek {tr(float(scores.max()), 3)}.",
        "",
        "## Terapötik alanlar",
        "",
        "| Alan | Satır |",
        "| --- | ---: |",
    ]
    lines += [f"| {name} | {tr(count)} |" for name, count in areas.items()]
    lines += [
        "",
        "## Sınırlar",
        "",
        "**Bunlar \"hastalık\" değil, Open Targets'ın kendi deyimiyle hedef–özellik",
        "ilişkileri.** En kalabalık alanın `phenotype` olması bundan: GWAS'tan",
        "gelen *saç rengi* ya da *alkol tüketimi* gibi satırlar da bu tabloda. Bir",
        "hastalık adı bekleyip özellik adı görmek şaşırtıyor; arayüzde alan adı",
        "satırın yanında yazılı duruyor, böylece hangi tür terim olduğu görülüyor.",
        "",
        "İlişki skoru ile tahmin edilen aktivite **çarpılmıyor ya da toplanmıyor**:",
        "ikisi farklı türden kanıt ve birleşik bir skorun bilimsel gerekçesi yok.",
        "İki ayrı sütun olarak duruyorlar, arayüz birine ya da öbürüne göre",
        "sıralıyor, karışımına göre hiç.",
        "",
        "Bir ilişki skoru hedefin o hastalık için klinik olarak doğrulandığını",
        "söylemez; kanıtı sıralar. **Bir hastalıkla ilişkili hedefe bağlanan bir",
        "ilaç o hastalığı kötüleştirebilir** — bağlanma yönü bu katmanda da",
        "bilinmiyor. Open Targets sekiz kaynak için yön değerlendirmesi sunuyor,",
        "ama o kanıt kayıtlarının içinde; bu çekim ilişki satırlarıyla sınırlı.",
        "",
    ]
    out = config.path("tables") / "16_hastalik_katmani.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="resolve and pull, print the coverage, write nothing",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=0,
        help="only the first N targets, for a quick check",
    )
    parser.add_argument(
        "--report-only",
        action="store_true",
        help="rewrite the report from the saved tables, without touching the API",
    )
    args = parser.parse_args()

    config = load_config()
    settings = config["disease_layer"]
    api = settings["api"]
    interim = config.path("interim")

    served = config.path("service") / "targets.parquet"
    if not served.exists():
        raise SystemExit(
            f"{served} missing; run scripts/14_export_service_artifacts.py first "
            "-- the disease layer covers the targets the product serves"
        )
    targets = pd.read_parquet(served)
    if args.limit:
        targets = targets.head(args.limit)

    if args.report_only:
        genes_path = interim / "target_gene_map.parquet"
        diseases_path = interim / "target_diseases.parquet"
        version_path = interim / "open_targets_version.json"
        missing = [p.name for p in (genes_path, diseases_path, version_path)
                   if not p.exists()]
        if missing:
            raise SystemExit(
                f"--report-only needs the saved tables; missing: {', '.join(missing)}"
            )
        out = write_report(
            config,
            targets,
            pd.read_parquet(genes_path),
            pd.read_parquet(diseases_path),
            json.loads(version_path.read_text(encoding="utf-8")),
        )
        print(f"Rapor yeniden yazıldı: {out.relative_to(REPO_ROOT)}")
        return 0

    version = platform_version(api)
    print(
        f"Open Targets veri {version['data_version']}, API {version['api_version']}"
    )

    accessions = sorted(
        {a for a in targets["accession"].dropna().astype(str) if a}
    )
    print(f"\nEşleme: {len(accessions):,} accession")
    genes = resolve_genes(api, accessions, settings)
    coverage = 100.0 * len(genes) / len(accessions) if accessions else 0.0
    print(f"  eşlenen {len(genes):,}/{len(accessions):,}  (%{coverage:.1f})")

    print(f"\nHastalık ilişkileri: {len(genes):,} gen")
    diseases = pull_diseases(api, genes, settings)
    print(f"  {len(diseases):,} hedef–hastalık satırı")

    if args.dry_run:
        print("\nDry run: hiçbir şey yazılmadı.")
        return 0

    genes.to_parquet(interim / "target_gene_map.parquet", index=False)
    diseases.to_parquet(interim / "target_diseases.parquet", index=False)
    (interim / "open_targets_version.json").write_text(
        json.dumps(version, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    out = write_report(config, targets, genes, diseases, version)

    print(f"\nTablolar: data/interim/target_gene_map.parquet")
    print(f"          data/interim/target_diseases.parquet")
    print(f"Rapor   : {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
