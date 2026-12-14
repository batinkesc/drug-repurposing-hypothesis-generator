"""View A as an HTTP service: one molecule in, a ranked target profile out.

    uvicorn api.main:app --host 127.0.0.1 --port 8000

The bundle is loaded once at start-up (`dti.artifacts.load_bundle`) and the
served model is M0 (K69), so a request is one LightGBM call over 565 rows and
some table lookups. Nothing here imports torch.

**Every response that carries a prediction carries the claim limit.** K27 is
not a footer in the frontend: it travels in the JSON, from the bundle, so a
client that renders only the rows still has the sentence to render. The
product's output unit is a binding hypothesis of unknown direction, and the
API says so in the same payload as the numbers.

**The API ranks, it does not decide.** Both axes are returned on every row and
neither is named "the score"; `sort` only picks the order. A client is free to
sort the other way, which is the point of returning both.

**Failure modes are answers, not 500s.** An unreadable molecule is a 422 with
the reason, a target that is not in scope is a 404, and a novelty bucket with
too few calibration residuals comes back with `interval_certified: false` and
no numbers rather than an interval nobody measured.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from fastapi import Depends, FastAPI, HTTPException, Query  # noqa: E402
from fastapi.responses import FileResponse  # noqa: E402
from fastapi.staticfiles import StaticFiles  # noqa: E402
from pydantic import BaseModel, Field  # noqa: E402

from dti.artifacts import Bundle, BundleError, load_bundle  # noqa: E402
from dti.config import load_config  # noqa: E402
from dti.predict import (  # noqa: E402
    UnreadableMolecule,
    evidence_for,
    fingerprint_query,
    predict_targets,
    rank,
)

# What the product never claims, served verbatim beside every prediction. The
# design document puts these sentences on the limits page; they are here as
# well because a client can show the rows without ever fetching that page.
NEVER_CLAIMS = [
    "Bu araç terapötik fayda iddia etmez.",
    "Düşük bir tahmin, çiftin etkileşimsiz olduğunu göstermez; "
    "ChEMBL güvenilir negatif içermez.",
    "Model etki yönü tahmin etmez; yön yalnız bilinen çiftlerde, "
    "ChEMBL'in kendi kaydından gösterilir.",
    "Üretilen sayı bir tahmin aralığıdır, güven aralığı değildir.",
    "%80 kapsama garantisi hiç ölçülmemiş ilaç–hedef kombinasyonlarına "
    "otomatik olarak taşınmaz.",
]

app = FastAPI(
    title="İlaç–hedef hipotez üreteci",
    description=(
        "Bir molekülün tahmin edilen protein hedeflerini, belirsizlik "
        "işaretleri ve ölçülmüş kanıtla birlikte sıralar."
    ),
    version="0.1.0",
)


@lru_cache(maxsize=1)
def get_bundle() -> Bundle:
    """Load the bundle once per process.

    Cached rather than loaded per request: the fingerprint matrix is the
    largest thing in the bundle and reading it per request would dominate the
    response time. `lru_cache` also means a bundle that fails to load fails
    the first request with its own message instead of at import time, so the
    process starts and `/health` can say what is wrong.
    """
    config = load_config()
    return load_bundle(config.path("service"))


def bundle_dependency() -> Bundle:
    try:
        return get_bundle()
    except BundleError as error:
        raise HTTPException(status_code=503, detail=str(error)) from error


class ViewARequest(BaseModel):
    """View A's input: a SMILES, or a ChEMBL molecule id the bundle knows."""

    smiles: str | None = Field(
        default=None, description="Sorgu molekülünün SMILES gösterimi"
    )
    molecule_chembl_id: str | None = Field(
        default=None,
        description=(
            "Pakette ölçümü bulunan bir ChEMBL molekül kimliği; serbest "
            "metin ilaç adı henüz desteklenmiyor"
        ),
    )
    sort: str | None = Field(
        default=None, description="raw_prediction veya target_standardised"
    )
    limit: int | None = Field(
        default=50, ge=1, le=1000, description="Döndürülecek hedef sayısı"
    )
    evidence: int = Field(
        default=0,
        ge=0,
        le=50,
        description=(
            "Her satır için kaç ölçülmüş analog döndürülsün; 0 ise kanıt "
            "paneli ayrı uçtan istenir"
        ),
    )


def _resolve_smiles(bundle: Bundle, request: ViewARequest) -> str:
    """Turn the request into one canonical SMILES, or say why it cannot.

    A free-text drug name is NOT resolved here. The bundle ships no synonym
    table, and guessing a molecule from a name is exactly the kind of silent
    substitution this project refuses elsewhere -- a wrong molecule would
    produce a complete, confident, wrong profile.
    """
    if request.smiles and request.molecule_chembl_id:
        raise HTTPException(
            status_code=422,
            detail="smiles ve molecule_chembl_id birlikte verilemez",
        )
    if request.smiles:
        return request.smiles
    if not request.molecule_chembl_id:
        raise HTTPException(
            status_code=422, detail="smiles ya da molecule_chembl_id gerekli"
        )

    measured = bundle.measurements
    hits = measured[measured["molecule_chembl_id"] == request.molecule_chembl_id]
    if hits.empty:
        raise HTTPException(
            status_code=404,
            detail=(
                f"{request.molecule_chembl_id} paketin ölçüm tablosunda yok; "
                "SMILES ile sorgulayın"
            ),
        )
    return str(hits.iloc[0]["canonical_smiles"])


@app.get("/health")
def health() -> dict[str, Any]:
    """Whether the service can answer, and what it is serving.

    Answers 200 whatever is wrong. This endpoint's whole job is to be
    readable on a projector, and a stack trace is not: a 500 here says only
    that something broke, while `ready: false` with the reason says which
    thing and often what to do about it.

    It catches more than `BundleError` because the failures that actually
    happen are wider than that class. The image once started cleanly and
    then threw `OSError: libgomp.so.1: cannot open shared object file` at
    the first request, because LightGBM needs a system library the slim
    Python image does not carry. That is exactly the kind of thing this
    endpoint should name rather than hide behind a 500.
    """
    try:
        bundle = get_bundle()
    except BundleError as error:
        return {"ready": False, "reason": str(error)}
    except Exception as error:  # noqa: BLE001 -- see the docstring
        # Only here. Every other endpoint still lets an unexpected error
        # surface, because a silent wrong answer is worse than a loud 500.
        return {
            "ready": False,
            "reason": f"{type(error).__name__}: {error}",
            "reason_kind": "unexpected",
        }
    return {
        "ready": True,
        "model": bundle.manifest["model"],
        "bundle_version": bundle.manifest["bundle_version"],
        "n_targets": bundle.n_targets,
        "n_measurements": bundle.manifest["n_measurements"],
        "level": bundle.level,
        "disease_layer": bool(bundle.has_disease_layer),
    }


@app.get("/api/limits")
def limits(bundle: Bundle = Depends(bundle_dependency)) -> dict[str, Any]:
    """The claim limit, the licence and what the product never says."""
    return {
        "claim_limit": bundle.manifest["claim_limit"],
        "never_claims": NEVER_CLAIMS,
        "licence": bundle.manifest["licence"],
        "attribution": bundle.manifest["attribution"],
        "output": "prediction_interval",
        "level": bundle.level,
        "calibration": {
            "regime": bundle.calibration.get("regime"),
            "variant": bundle.calibration.get("variant"),
            "seed": bundle.calibration.get("seed"),
            "per_bucket": bundle.calibration["per_bucket"],
            "seed_spread_is_not_merged": True,
        },
    }


@app.get("/api/scope")
def scope(bundle: Bundle = Depends(bundle_dependency)) -> dict[str, Any]:
    """Which targets are in scope, grouped by family."""
    families = (
        bundle.targets.groupby("family")
        .agg(n_targets=("tid", "size"), mean_pchembl=("train_mean", "mean"))
        .reset_index()
    )
    return {
        "n_targets": bundle.n_targets,
        "n_molecules": bundle.manifest["n_molecules"],
        "n_measurements": bundle.manifest["n_measurements"],
        "families": families.to_dict("records"),
        "note": (
            "Aile yalnız bir gruplandırma etiketidir; modelin girdisi ya da "
            "bölme ölçütü değildir."
        ),
    }


@app.post("/api/view-a")
def view_a(
    request: ViewARequest, bundle: Bundle = Depends(bundle_dependency)
) -> dict[str, Any]:
    """Görünüm A: bir molekülden sıralanmış hedef profiline."""
    smiles = _resolve_smiles(bundle, request)
    sort = request.sort or bundle.manifest["default_sort"]
    if sort not in bundle.manifest["ranking_axes"]:
        raise HTTPException(
            status_code=422,
            detail=(
                f"sort {sort!r} tanınmıyor; "
                f"seçenekler {bundle.manifest['ranking_axes']}"
            ),
        )

    try:
        query_bits = fingerprint_query(
            smiles, n_bits=int(bundle.fingerprints.shape[1])
        )
    except UnreadableMolecule as error:
        raise HTTPException(status_code=422, detail=str(error)) from error

    rows, summary = predict_targets(bundle, smiles, query_bits=query_bits)
    ordered = rank(rows, sort, request.limit)

    payload = [row.as_dict() for row in ordered]
    if request.evidence:
        # The panel is attached to the rows the client will actually show, so
        # a 50-row profile does not pay for 50 neighbour searches it will not
        # render. The client asks for more by raising `evidence`.
        for row, source in zip(payload, ordered):
            row["evidence"] = [
                analogue.as_dict()
                for analogue in evidence_for(
                    bundle, source.tid, query_bits, limit=request.evidence
                )
            ]

    return {
        "query": summary,
        "sort": sort,
        "ranking_axes": bundle.manifest["ranking_axes"],
        "targets": payload,
        "claim_limit": bundle.manifest["claim_limit"],
        "attribution": bundle.manifest["attribution"],
    }


@app.get("/api/evidence")
def evidence(
    tid: int = Query(..., description="Hedefin tid değeri"),
    smiles: str = Query(..., description="Sorgu molekülünün SMILES gösterimi"),
    limit: int | None = Query(default=None, ge=1, le=50),
    bundle: Bundle = Depends(bundle_dependency),
) -> dict[str, Any]:
    """Sinyal 4: bu hedef için en yakın ÖLÇÜLMÜŞ analoglar."""
    if int(tid) not in set(bundle.targets["tid"].tolist()):
        raise HTTPException(status_code=404, detail=f"tid {tid} kapsamda değil")

    try:
        query_bits = fingerprint_query(
            smiles, n_bits=int(bundle.fingerprints.shape[1])
        )
    except UnreadableMolecule as error:
        raise HTTPException(status_code=422, detail=str(error)) from error

    analogues = evidence_for(bundle, tid, query_bits, limit=limit)
    return {
        "tid": tid,
        "n": len(analogues),
        "source": "measured_only",
        "analogues": [analogue.as_dict() for analogue in analogues],
        "attribution": bundle.manifest["attribution"],
    }


@app.get("/api/diseases")
def diseases(
    tid: int = Query(..., description="Hedefin tid değeri"),
    limit: int | None = Query(default=None, ge=1, le=50),
    bundle: Bundle = Depends(bundle_dependency),
) -> dict[str, Any]:
    """Hastalık katmanı: bu hedefin Open Targets ilişkileri (K75).

    Kendi ucu, çünkü ilişkiler 50 satırlık bir profile iliştirilseydi istek
    başına 1.000 satır taşınırdı; kanıt paneli de aynı sebeple ayrı duruyor.

    Sıralama yalnız ilişki skoruna göre. Tahmin edilen aktiviteyle
    birleştirilmiyor: ikisi farklı türden kanıt ve birleşik bir skorun
    bilimsel gerekçesi yok.
    """
    if int(tid) not in set(bundle.targets["tid"].tolist()):
        raise HTTPException(status_code=404, detail=f"tid {tid} kapsamda değil")

    layer = bundle.manifest.get("disease_layer")
    if bundle.diseases is None or not layer:
        # 200, not 404: the target exists and the service is healthy, the
        # layer simply is not in this bundle. A 404 would make the client
        # think it asked for the wrong target.
        return {
            "tid": tid,
            "available": False,
            "n": 0,
            "associations": [],
            "reason": (
                "Bu pakette hastalık katmanı yok; "
                "scripts/15_pull_disease_layer.py koşturulup paket yeniden "
                "dışa aktarılmalı."
            ),
        }

    rows = bundle.diseases[bundle.diseases["tid"] == int(tid)]
    rows = rows.sort_values("association_score", ascending=False)
    if limit:
        rows = rows.head(limit)

    associations = [
        {
            "disease_id": row["disease_id"],
            "disease_name": row["disease_name"],
            "association_score": float(row["association_score"]),
            "therapeutic_areas": list(row["therapeutic_areas"]),
            "datasources": [
                {"id": name, "score": float(score)}
                for name, score in zip(row["datasources"], row["datasource_scores"])
            ],
        }
        for _, row in rows.iterrows()
    ]
    total = int(rows["associations_total"].iloc[0]) if len(rows) else 0

    return {
        "tid": tid,
        "available": True,
        "symbol": str(rows["approved_symbol"].iloc[0]) if len(rows) else None,
        "n": len(associations),
        # What the target really has, against what the bundle kept. Without
        # it a reader would take 20 for the whole story.
        "n_total_in_open_targets": total,
        "associations": associations,
        "source": layer["source"],
        "data_version": layer["data_version"],
        "pulled_on": layer["pulled_on"],
        "licence": layer["licence"],
        "limit": layer["limit"],
        # Repeated on every response on purpose: the design says this line
        # appears wherever the disease layer appears.
        "direction_warning": (
            "Bir hedefe bağlanmak o hedefi aktive mi inhibe mi ettiğini "
            "söylemez; bir hastalıkla ilişkili hedefe bağlanan bir ilaç o "
            "hastalığı kötüleştirebilir."
        ),
    }


# --------------------------------------------------------------------------
# The built frontend, when it is there
# --------------------------------------------------------------------------
#
# One process serves the API and View A, so nothing in the frontend carries a
# host that would have to be rebuilt per environment -- which is also demo
# fallback 1: a single container, no network between two services, nothing to
# go wrong on defence day between the browser and the model.
#
# Mounted only when `web/dist/web/browser` exists, so the API runs on its own
# during development and the tests do not need a built frontend.

WEB_DIST = Path(__file__).resolve().parents[1] / "web" / "dist" / "web" / "browser"


def mount_frontend(application: FastAPI, dist: Path = WEB_DIST) -> bool:
    """Serve the built Angular app at `/`, returning whether it was found."""
    if not (dist / "index.html").is_file():
        return False

    @application.get("/", include_in_schema=False)
    def index() -> FileResponse:
        return FileResponse(dist / "index.html")

    application.mount(
        "/", StaticFiles(directory=dist, html=True), name="web"
    )
    return True


# Last, so that every API route is registered before "/" swallows the rest.
FRONTEND_MOUNTED = mount_frontend(app)
