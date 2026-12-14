# API belgesi — aşama 9 servisi

Taban adres: servis nerede çalışıyorsa orası. Arayüz göreceli adres kullanıyor,
yani API ile aynı süreçten servis ediliyor ve pakette gömülü bir host yok.

```bash
docker compose up        # http://127.0.0.1:8000
```

Kimlik doğrulama yok: servis salt okunur ve port yerel arayüze bağlı. Açık ağa
koymadan önce bir şeyin önüne alınması gerekir.

Aşağıdaki örneklerde **alan adları gerçek**, değerler temsilîdir.

---

## `GET /health`

Servis cevap verebiliyor mu ve ne servis ediyor. Paket yoksa da **200** dönüyor:
projeksiyonda okunabilir bir hata, çöken bir süreç değil.

```json
{
  "ready": true,
  "model": "M0",
  "bundle_version": 3,
  "n_targets": 565,
  "n_measurements": 283353,
  "disease_layer": true,
  "level": 0.8
}
```

Paket eksikse:

```json
{
  "ready": false,
  "reason": "service bundle at /app/data/service is missing manifest.json, ...; re-run scripts/14_export_service_artifacts.py"
}
```

---

## `GET /api/limits`

İddia sınırı, lisans ve ürünün asla söylemedikleri. **Arayüz bu metni kendi
yazmıyor, buradan alıyor** — sınır değişirse arayüzü yeniden derlemek
gerekmiyor.

```json
{
  "claim_limit": "...K27'nin cümlesi...",
  "never_claims": ["...", "...", "...", "...", "..."],
  "licence": "CC BY-SA 3.0",
  "attribution": "Veri kaynağı: ChEMBL 37, EMBL-EBI, CC BY-SA 3.0. ...",
  "output": "prediction_interval",
  "level": 0.8,
  "calibration": {
    "regime": "RT",
    "variant": "per_bucket",
    "seed": 0,
    "per_bucket": { "yeni (<0.4)": 1.56, "ilişkili (0.4–0.7)": 1.40, "tanıdık (≥0.7)": 1.37 },
    "seed_spread_is_not_merged": true
  }
}
```

`seed_spread_is_not_merged` bir bayrak değil, bir beyan: yarıçap servis edilen
modelin **kendi** tohumundan geliyor, öbür tohumlarınki manifest'te bağlam
olarak duruyor ve aralığa katılmıyor.

---

## `GET /api/scope`

Kapsamdaki hedefler, aile bazında.

```json
{
  "n_targets": 565,
  "n_molecules": 190339,
  "n_measurements": 283353,
  "families": [
    { "family": "gpcr", "n_targets": 175, "mean_pchembl": 7.07 }
  ],
  "note": "Aile yalnız bir gruplandırma etiketidir; modelin girdisi ya da bölme ölçütü değildir."
}
```

---

## `POST /api/view-a`

Bir molekülden sıralanmış hedef profiline. Ürünün ana ucu.

### İstek

| Alan | Tip | Varsayılan | Not |
| --- | --- | --- | --- |
| `smiles` | string | — | Sorgu molekülü |
| `molecule_chembl_id` | string | — | Paketin **ölçüm tablosunda** bulunan bir kimlik |
| `sort` | string | manifest'teki `default_sort` | `raw_prediction` veya `target_standardised` |
| `limit` | int, 1–1000 | 50 | Döndürülecek hedef sayısı |
| `evidence` | int, 0–50 | 0 | Satır başına kaç ölçülmüş analog iliştirilsin |

`smiles` ya da `molecule_chembl_id`'den **tam olarak biri** gerekli. İkisi
birden verilirse 422.

**Serbest metin ilaç adı çözülmüyor.** Pakette eşanlamlı tablosu yok; bir adı
molekule tahminle eşlemek yanlış molekülle eksiksiz ve kendinden emin bir
profil üretirdi.

```bash
curl -s -X POST http://127.0.0.1:8000/api/view-a \
  -H 'Content-Type: application/json' \
  -d '{"smiles": "CC(=O)Oc1ccccc1C(=O)O", "limit": 20, "evidence": 3}'
```

### Yanıt

```json
{
  "query": {
    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
    "novelty": 0.86,
    "novelty_bucket": "tanıdık (≥0.7)",
    "interval_certified": true,
    "interval_radius": 1.37,
    "level": 0.8,
    "n_targets": 565,
    "n_known_targets": 4,
    "reliable_targets": 212,
    "grey_targets": 295
  },
  "sort": "target_standardised",
  "ranking_axes": ["raw_prediction", "target_standardised"],
  "targets": [ /* aşağıdaki satır biçimi */ ],
  "claim_limit": "...",
  "attribution": "..."
}
```

Bir hedef satırı:

| Alan | Tip | Ne |
| --- | --- | --- |
| `tid`, `target_chembl_id`, `pref_name`, `family` | int, string ×3 | Hedefin kimliği |
| `prediction` | float | Tahmin edilen pChEMBL |
| `standardised` | float \| null | Hedefin eğitim ortalamasına göre z skoru; hesaplanamıyorsa `null` |
| `interval_low`, `interval_high` | float \| null | Tahmin aralığının uçları |
| `interval_certified` | bool | `false` ise kovada kalibrasyon tabanı tutmuyor; uçlar `null` |
| `novelty` | float | Eğitim moleküllerine en yüksek Tanimoto |
| `novelty_bucket` | string | `yeni (<0.4)`, `ilişkili (0.4–0.7)`, `tanıdık (≥0.7)` |
| `reliability_flag` | string | `model ortalamadan iyi`, `gri: ortalamadan iyi değil` veya `değerlendirme yetersiz` |
| `reliability_beat_rate` | float \| null | Kat dışı koşuda B1'i geçme oranı |
| `reliability_n` | int | O oranın dayandığı kat dışı tahmin sayısı |
| `known_pair` | bool | Bu çift veride **ölçülmüş** mü |
| `known_action_type` | string \| null | Yalnız bilinen çiftlerde, ChEMBL'in kendi kaydından |
| `known_pchembl` | float \| null | Yalnız bilinen çiftlerde, ölçülmüş değer |
| `evidence` | dizi | Yalnız istekte `evidence > 0` ise |

**Dört sinyal dört ayrı alan.** Tek bir güvenilirlik skoruna toplanmıyorlar:
kimyasal yenilik molekülün, hedef güvenilirliği hedefin, aralık ikisinin
birleşiminin durumunu anlatıyor. Toplamak hangisinin bozuk olduğunu saklardı.

**`known_pair: true` olan satır tahmin değil, kayıt.** Model yine de bir sayı
üretiyor, ama o satırda ölçülmüş değer de geliyor; ikisini karıştırmamak
istemcinin işi.

### Sıralama eksenleri

- `raw_prediction` — modelin ham tahmini. Hedef ortalamalarının farkı yüzünden
  liste, kolay hedeflerle dolar.
- `target_standardised` — hedefin kendi eğitim dağılımına göre. "Bu hedef için
  beklenenden yüksek mi" sorusunu sorar. `standardised` değeri `null` olan
  satırlar bu eksende **sona** düşüyor, araya karışmıyor.

Manifest hangi eksenlerin tanındığını (`ranking_axes`) ve varsayılanı
(`default_sort`) taşıyor; tanınmayan bir eksen 422 dönüyor.

---

## `GET /api/evidence`

Sinyal 4: bir hedef için en yakın **ölçülmüş** analoglar. `view-a`'nın
`evidence` alanıyla aynı veriyi veriyor; ayrı uç, 50 satırlık bir profilin
çizilmeyecek 50 komşuluk aramasını ödememesi için.

| Parametre | Tip | Not |
| --- | --- | --- |
| `tid` | int | Hedefin `tid` değeri (zorunlu) |
| `smiles` | string | Sorgu molekülü (zorunlu) |
| `limit` | int, 1–50 | Varsayılan manifest'ten |

```json
{
  "tid": 11489,
  "n": 3,
  "source": "measured_only",
  "analogues": [
    {
      "chembl_id": "CHEMBL25",
      "canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "similarity": 1.0,
      "measured_pchembl": 4.52,
      "action_type": "INHIBITOR"
    }
  ],
  "attribution": "..."
}
```

`source: "measured_only"` sabit: panelde tahmin yok. Panelin işi "bu hedefte ne
ölçülmüş" sorusunu cevaplamak, modeli desteklemek değil.

---

## `GET /api/diseases`

Hastalık katmanı: bir hedefin Open Targets ilişkileri (K75, K76). Kanıt paneli
gibi kendi ucu, aynı sebeple — ilişkiler 50 satırlık bir profile iliştirilseydi
istek başına 1.000 satır taşınırdı.

| Parametre | Tip | Not |
| --- | --- | --- |
| `tid` | int | Hedefin `tid` değeri (zorunlu) |
| `limit` | int, 1–50 | Varsayılan: hepsi |

```json
{
  "tid": 11489,
  "available": true,
  "symbol": "ABL1",
  "n": 20,
  "n_total_in_open_targets": 1340,
  "associations": [
    {
      "disease_id": "MONDO_0011996",
      "disease_name": "chronic myeloid leukemia",
      "association_score": 0.826,
      "therapeutic_areas": ["genetic, familial or congenital disease"],
      "datasources": [
        { "id": "clinical_precedence", "score": 0.99 },
        { "id": "eva", "score": 0.86 }
      ]
    }
  ],
  "source": "Open Targets Platform",
  "data_version": "26.09",
  "pulled_on": "2026-12-14",
  "licence": "CC0 (platform); per-source licences apply",
  "limit": "...",
  "direction_warning": "Bir hedefe bağlanmak o hedefi aktive mi inhibe mi ettiğini söylemez; ..."
}
```

Sıralama **yalnız** `association_score`'a göre. Bu skor tahmin edilen
aktiviteyle çarpılmıyor ya da toplanmıyor: ikisi farklı türden kanıt ve
birleşik bir skorun bilimsel gerekçesi yok. Yanıtta birleşik bir alan yok ve
bir test bunu sabitliyor.

`n_total_in_open_targets` panelde kaç tanesinin **gösterilmediğini** söylüyor:
hedef başına skoru en yüksek 20 ilişki saklanıyor, ama bir hedefin gerçek
ilişki sayısı ortanca 496, en çok 5.860.

`direction_warning` her yanıtta var, çünkü tasarım bu satırın hastalık
katmanının göründüğü **her yerde** durmasını istiyor.

Paket hastalık katmanı olmadan dışa aktarıldıysa yanıt **404 değil 200**:

```json
{
  "tid": 11489,
  "available": false,
  "n": 0,
  "associations": [],
  "reason": "Bu pakette hastalık katmanı yok; scripts/15_pull_disease_layer.py koşturulup paket yeniden dışa aktarılmalı."
}
```

Hedef var ve servis sağlıklı; eksik olan yalnız katman. 404 dönseydi istemci
yanlış hedefi sorduğunu sanırdı.

---

## Hata halleri

Hata bir yanıttır, 500 değil.

| Durum | Kod | Ne zaman |
| --- | --- | --- |
| Okunamayan molekül | 422 | RDKit SMILES'i çözemiyor; sıfır bitli parmak izi modele girmiyor |
| Eksik veya çakışan girdi | 422 | `smiles` ve `molecule_chembl_id` birlikte, ya da ikisi de yok |
| Tanınmayan sıralama ekseni | 422 | `sort` manifest'in `ranking_axes` listesinde değil |
| Kapsam dışı hedef | 404 | `tid` paketin hedef tablosunda yok |
| Ölçüm tablosunda olmayan kimlik | 404 | `molecule_chembl_id` pakette yok — SMILES ile sorgulanabilir |
| Paket yüklenemedi | 503 | `/health` gerekçeyi söylüyor |

Kapsam dışı bir hedef için tahmin **uydurulmuyor**: 404, projenin başka
yerlerde de reddettiği sessiz ikamenin karşılığı.

---

## Tahmin taşıyan her yanıt iddia sınırını taşır

`claim_limit` ve `attribution` `view-a` yanıtının içinde. K27 arayüzün altındaki
bir dipnot değil: cümle paketten gelip JSON'un içinde yolculuk ediyor, böylece
yalnız satırları çizen bir istemcinin elinde de duruyor.

Lisans gereği de böyle: ölçüm tablosu ve komşuluk indeksi ChEMBL'den
türetilmiştir (CC BY-SA 3.0), ve atıfsız bir paket zaten yüklenmiyor.
