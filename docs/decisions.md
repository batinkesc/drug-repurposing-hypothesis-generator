# Karar defteri / Decision log

Her karar: ne, neden, nerede uygulandı. Tasarım dokümanından (`00_project_design_tr.md`)
sapmalar ve ona yapılan eklemeler burada izlenir.

Each entry: what, why, where it is implemented. Deviations from and additions
to the design document are tracked here.

---

## 2026-10-26 — Kurulum kararları / Setup decisions

### K1. ChEMBL tam SQLite dağıtımı, web API değil
**TR:** Veri ChEMBL'in numaralı sürüm SQLite dağıtımından çekilir.
**EN:** Data comes from a numbered ChEMBL SQLite release, not the web API.

**Neden / Why:** Sürüm sabitlemesi tekrarlanabilirlik iddiasının parçası; web
API sorguları sürüm damgası taşımaz ve `predicted_binding_domains` tablosuna
erişim kısıtlı. Ayrıca offline çalışma on binlerce sorguyu saatler yerine
dakikalara indirir.

**Nerede / Where:** `scripts/00_download_chembl.py`, `docs/versions.md`

### K2. Veri kaynağı sürümleri de sabitlenir
**TR:** ChEMBL sürüm numarası ve arşiv SHA-256'sı, UniProt release tarihi
`docs/versions.md`'ye yazılır.
**EN:** The ChEMBL release number with the archive SHA-256, and the UniProt
release date, are recorded in `docs/versions.md`.

**Neden / Why:** Tasarım dokümanı RDKit/transformers/PyTorch sürümlerini
sabitliyor ama veri kaynağının sürümünü değil. ChEMBL sürümleri arasında
aktivite kayıtları ve PPDMs alan eşleme kapsamı değişiyor — bu boşluk
tekrarlanabilirlik iddiasını eksik bırakıyordu. *(Tasarım dokümanına ek.)*

**Nerede / Where:** `scripts/00_download_chembl.py:record_version`

### K3. Python 3.12.10 + venv/pip, conda değil
**TR:** Ortam `py -3.12 -m venv` ile kurulur, paketler `requirements.txt`'ten
pip ile gelir. conda kullanılmaz.
**EN:** A `venv` on Python 3.12.10 with pip-installed pinned requirements;
conda is not used.

**Neden / Why:** Sistemin varsayılan Python'u 3.14.6 ve RDKit/PyTorch için
güvenilir tekerlek yok. İlk tasarımda conda öngörülmüştü ama makinede conda
kurulu değil, kurulu olan 3.12.10 ise sabitlenen her paketin cp312 tekerleğini
destekliyor — RDKit, PyTorch cu124, LightGBM dahil. conda'nın tek gerçek
avantajı MMseqs2'yi paket olarak vermesiydi; o da Windows'ta zaten ayrı binary
olarak kurulacağı için avantaj kalmadı. İki ortam dosyası tutmak yerine tek
yol: pip.

**Nerede / Where:** `requirements.txt`, `docs/setup_notes.md`
*(Bu karar `environment.yml`'in yerini aldı; o dosya kaldırıldı.)*

### K3b. İndirme paralel ve kaldığı yerden devam eder
**TR:** ChEMBL arşivi varsayılan olarak 8 bağlantıyla, bayt aralıkları
bölüştürülerek indirilir; kesilen indirme `.part` dosyasından devam eder.
**EN:** The ChEMBL archive is fetched over 8 byte-range connections by default
and an interrupted download resumes from the `.part` file.

**Neden / Why:** Ölçüldü: EBI her bağlantıyı ~1,5 MB/s ile sınırlıyor, yerel
bant genişliğinden (1 Gbit) bağımsız olarak. Tek akışla 5,8 GB arşiv ~1 saat
sürüyordu ve indirme kesilirse baştan başlamak gerekiyordu. Sunucu
`Accept-Ranges: bytes` döndürdüğü için kalan baytlar bölüştürülebiliyor.
Resume kuralı: `.part` dosyasına yalnız tam ve boyutu doğrulanmış aralıklar
eklenir, yani yarım bir parça asla diske yazılmış sayılmaz.

**Nerede / Where:** `scripts/00_download_chembl.py:download`

### K4. Kod İngilizce, raporlar iki dilli
**TR:** Değişken/fonksiyon isimleri ve kod yorumları İngilizce; tablolar,
ölçüm çıktıları, loglar ve dokümanlar hem Türkçe hem İngilizce.
**EN:** Code and code comments in English; tables, measurement outputs, logs
and docs in both Turkish and English.

**Neden / Why:** Tez iki dilde yazılacak. Çıktıları baştan iki dilli üretmek,
sonradan tüm tabloları çevirmekten ucuz.

**Nerede / Where:** `config.yaml: project.report_languages`,
`config.py:family_label`, `families.yaml: name_tr / name_en`

### K5. Rapor çıktıları tez şablonundan bağımsız
**TR:** Tüm tablolar `reports/tables/` içinde ayrı CSV + Markdown; figürler
`reports/figures/` içinde vektörel. Tez metnine gömülü üretilmez.
**EN:** Tables as standalone CSV + Markdown, figures as vector files; never
generated inline into the thesis text.

**Neden / Why:** Bölümün zorunlu tez formatı henüz verilmedi, sonradan
gelebilir. Şablon geldiğinde metin taşınır, tablo ve figürler yeniden
üretilmez.

**Nerede / Where:** `config.yaml: paths.tables / paths.figures`

---

## Tasarım dokümanına eklenen ölçüm kararları / Additions to the design

Bunlar tasarım dokümanında yoktu; gerekçeleri ilgili yapılandırma satırının
yanında da duruyor.

### K6. R4'te RMSE üç biçimde raporlanır
**TR:** Ham, ortalama-kaydırmalı, ve lineer kalibrasyonlu.
**EN:** Raw, mean-shifted, and linearly calibrated.

**Neden / Why:** Aileler pChEMBL dağılımının ortalaması bakımından farklı.
Dışarıda bırakılan aileye geçişte model sistematik bir kayma yapar: RMSE
patlar ama Spearman korunabilir. Tek bir ham RMSE "transfer çöktü" der, oysa
sıralama bilgisi aktarılmış, yalnız ölçek kaymış olabilir. Üç varyant arasındaki
fark, transferin ne kadarının sıralama ne kadarının ölçek olduğunu doğrudan
verir — ve yeniden konumlandırma iddiası (D6) için asıl önemli olan sıralama.

**Nerede / Where:** `config.yaml: evaluation.r4_rmse_variants`

### K7. Karıştırma kontrolü (D3) iki varyantlı
**TR:** Global karıştırma + aile içi karıştırma.
**EN:** Global shuffling plus within-family shuffling.

**Neden / Why:** Protein gömmesini rastgele *herhangi* bir proteinle
değiştirmek, model yalnızca aileyi ayırt ediyorsa bile skoru düşürür — yani
testi geçmek kolay. Aile içi karıştırmada performans düşmüyorsa model proteini
değil aileyi okuyordur, ki bu doğrudan çalışmanın ana sorusu. Ek maliyeti yok.

**Nerede / Where:** `config.yaml: evaluation.diagnostics.shuffle_control.variants`

### K8. R4b için minimum örneklem eşiği baştan sabit
**TR:** 0,4 Tanimoto süzmesinden sonra 200 kayıttan az kalırsa o aile için R4b
skorlanmaz, yalnız kalan kayıt sayısı bildirilir.
**EN:** If fewer than 200 records survive the similarity filter, R4b is not
scored for that family; only the surviving count is reported.

**Neden / Why:** Süzme bazı ailelerde test kümesini birkaç düzineye indirebilir;
o skorun güven aralığı anlamsız olur. Eşik veriye bakılmadan sabitlenmezse
sonradan seçilmiş eşik olur.

**Nerede / Where:** `config.yaml: splits.r4_family.r4b_min_test_records`

### K9. Havuzlama yöntemi ablasyon listesine eklendi
**TR:** Ortalama havuzlama vs CLS token (hem ESM-2 hem ChemBERTa-2).
**EN:** Mean pooling vs CLS token, both towers.

**Neden / Why:** Donuk gömmelerle bedava bir ablasyon ve etkisi bazen ESM-2
650M vs 35M farkından büyük.

**Nerede / Where:** `config.yaml: models.m1_frozen_lm.pooling`

### K10. pChEMBL yeniden hesaplanmaz, doğrulanır
**TR:** ChEMBL'in `pchembl_value` alanı kullanılır, kendi dönüşümümüzle 0,01
toleransla karşılaştırılır.
**EN:** ChEMBL's own `pchembl_value` is used and cross-checked against our
conversion within 0.01.

**Neden / Why:** Sessizce yeniden hesaplamak yerine doğrulamak hem hızlı hem
denetlenebilir; uyuşmayan kayıtlar düşürme tablosunda görünür.

**Nerede / Where:** `config.yaml: normalisation.use_chembl_pchembl`

---

---

## 2026-10-27 — ChEMBL 37 envanteri / ChEMBL 37 inventory

### K11. Aile eşlemesi düzleştirilmiş sınıf yolunun ön ek eşleşmesiyle yapılır
**TR:** Aile ataması, `protein_class_desc` dizgisinin küçük harfe çevrilmiş
halinde ön ek eşleşmesiyle yapılır — l1/l2 kolonlarıyla değil.
**EN:** Family assignment is a prefix match on the lowercased
`protein_class_desc` path, not on assumed l1/l2 columns.

**Neden / Why:** İlk eşleme varsayıma dayanıyordu ve yanlıştı. ChEMBL 37'de
ölçülen iki özellik eşlemeyi belirliyor:

1. Seviyeler **iki boşlukla** ayrılıyor: `enzyme  kinase  protein kinase`.
2. Yol her sınıfın `short_name`'inden kuruluyor, `pref_name`'inden değil —
   Family A GPCR'ler yolda `membrane receptor  7tm1` olarak geçiyor.

Yalnız l1 adını eşleştirmek yanlış: `enzyme%` bütün enzimleri topluyor, bu
yüzden kinaz ve proteaz ilk denemede birebir aynı sayıları (2.425 hedef,
1.083.520 aktivite) döndürdü. l2 `pref_name`'i eşleştirmek de yanlış: hedefler
ait oldukları en spesifik sınıfa bağlanıyor, bu yüzden l2 satırları neredeyse
boş görünüyor — ChEMBL 37'de "Kinase"a doğrudan 2 insan hedefi, "Protease"a 0
bağlıyken, kinaz ve proteaz **alt ağaçları** 446 ve 216 hedef taşıyor.

Doğrulama: nükleer reseptör sayısı 47 çıktı, literatürdeki ~48 ile uyumlu. Bu
uyum, ön eklere güvenmenin gerekçesi.

**Nerede / Where:** `config/families.yaml: class_path_prefixes`,
`src/dti/chembl.py:build_family_target_table`

### K12. Aile çakışması yok — ölçüldü, varsayılmadı
**TR:** On aile çifti üzerinde ölçüldü: hiçbir hedef birden fazla aileye
girmiyor.
**EN:** Measured across all ten family pairs: zero targets match more than one
family.

**Neden / Why:** Tasarım dokümanı bunu bir risk olarak listelemişti ("bir hedef
birden fazla aileye giriyor"). Risk gerçekleşmedi. Bu, R4'ün anlamlı olmasının
önkoşulu: hem kinaz hem proteaz sayılan bir hedef olsaydı, proteaz ailesi
dışarıda bırakıldığında o hedefin kayıtları eğitimde kalırdı. Çakışma
politikası (`ambiguous_policy: drop`) yine de kodda duruyor — ileride aile
listesi değişirse sessizce bozulmaması için.

**Nerede / Where:** `src/dti/chembl.py:build_family_target_table`

### K13. pChEMBL doğrulaması geçti: 0 uyuşmazlık
**TR:** Süzme ölçütlerine uyan kayıtların tamamında ChEMBL'in `pchembl_value`
alanı, bizim 9 − log10(nM) dönüşümümüzle 0,01 toleransı içinde uyuşuyor.
**EN:** Zero records disagree between ChEMBL's `pchembl_value` and our own
conversion within 0.01.

**Neden / Why:** E2'nin doğrulama adımının sonucu. Uyuşmazlık sıfır olduğu için
ChEMBL'in alanı olduğu gibi kullanılır ve yeniden hesaplama yapılmaz. Bu, bir
varsayımın ölçülerek kapatılmasıdır: sonuç farklı çıksaydı normalizasyon adımı
değişecekti.

**Nerede / Where:** `scripts/01_inspect_chembl.py:report_activity_profile`

### K14. Veri ölçeği beklenenden büyük — beş aile de kapsamda kalıyor
**TR:** Süzme sonrası beş aile toplam 1.078 hedef ve 1.081.125 aktivite
taşıyor. Dokümandaki "on binlerce ölçüm" beklentisi düşük bir tahmindi.
**EN:** After filtering the five families hold 1,078 targets and 1,081,125
activities; the design document's "tens of thousands" was an underestimate.

| Aile | Hedef | Aktivite | Benzersiz molekül |
| --- | --- | --- | --- |
| Kinazlar | 437 | 499.401 | 202.248 |
| GPCR'ler | 238 | 298.071 | 144.910 |
| Proteazlar | 205 | 146.441 | 77.032 |
| İyon kanalları | 156 | 86.774 | 54.028 |
| Nükleer reseptörler | 42 | 50.438 | 27.780 |

Bu tablo, aynı ölçümün ilk turundaki sayıların (1.259 hedef, 1.136.700
aktivite) yerini alıyor. İlk sorgu aktiviteleri şişiriyordu: hedefi
`target_components` üzerinden sınıfa bağlıyordu ve birden fazla bileşeni olan
bir hedefin aktiviteleri her bileşen için bir kez sayılıyordu. Geçici
`fam_target` tablosu hedef başına tek satır tuttuğu için bu çift sayım ortadan
kalktı. Buradaki sayılar yalnız aktivitesi olan hedefleri içerir; sınıf
eşleşmesi olup süzmeden geçen hiç ölçümü olmayan hedefler (örneğin 124 GPCR)
burada görünmez.

**Neden / Why:** Dokümanın 1. aşama kontrol noktası "veri profili beklenenden
küçük çıkarsa kapsamı üç aileye indir" diyordu. Tersi oldu: en küçük aile olan
nükleer reseptörlerde bile 50 binden fazla ölçüm var, yani beş ailenin hepsi
makul bir eşiği geçiyor. Kapsam daraltma kararı gerekmedi.

Not: iyon kanalları hedef sayısı bakımından nükleer reseptörlerden büyük ama
dokümanda "en zor transfer testi" olarak işaretlenmişti. Zorluk veri
miktarından değil, bu ailenin diğerlerinden yapısal farklılığından beklenmişti;
bu beklenti deneyle sınanacak.

**Nerede / Where:** `config/families.yaml` (başlıktaki yorum bloğu),
`reports/tables/01_chembl_inventory.md`

### K15. Birincil protein temsili bağlanma alanı olarak kalıyor — ölçüldü
**TR:** Tasarımın kararı doğrulandı. Ek olarak tam diziye geri düşme
(`fallback_to_full_sequence`) birincil temsilde **kapatıldı**.
**EN:** The design's choice is confirmed by measurement. In addition, the
full-sequence fallback is turned **off** for the primary representation.

**Ölçüm / Measurement** (`scripts/01b_representation_decision.py`, ChEMBL 37).
İki yol aynı birimde karşılaştırıldı — her ailenin aktivitelerinin etkilenen
payı:

| | Kinaz | GPCR | Proteaz | İyon kanalı | Nükleer reseptör | Yayılım |
| --- | --- | --- | --- | --- | --- | --- |
| A: Tam dizi — kırpılan ölçüm payı | %39,0 | %1,3 | %3,4 | %43,9 | %0,0 | **43,9 puan** |
| B: Bağlanma alanı — korunan ölçüm payı | %23,6 | %54,4 | %35,2 | %35,0 | %45,0 | **30,8 puan** |

Eşlenmiş alan uzunlukları: medyan 178–265 aa, en uzun 586 aa, **sınır üstü
alan sayısı sıfır**.

**Neden / Why:** Yol B iki ölçütte de önde — yayılım daha küçük (30,8 < 43,9)
ve kırpma tamamen ortadan kalkıyor. Ama asıl gerekçe sayıların büyüklüğü değil,
**zararların türünün farklı olması**:

- Kırpma **sistematik bilgi kaybıdır**: protein kısmen görülür ve bu, aileye
  bağlı oranlarda olur. Kinaz (birincil eğitim ailesi) ölçümlerinin %39'u,
  iyon kanalı (en zor transfer hedefi) ölçümlerinin %43,9'u etkilenirken GPCR
  %1,3 ve nükleer reseptör %0. Yani aileler arası performans farkı transferden
  değil kırpmadan gelebilir — dokümanın "ana soruyu tehdit eden karıştırıcı"
  dediği şey tam olarak budur ve ölçüm bu korkunun haklı olduğunu gösteriyor.
- Kapsam sınırı **örneklem kaybıdır**: daha az ölçüm kalır, kalanlar eksiksiz.

Örneklem kaybı istatistiksel gücü azaltır; sistematik kayıp yanlılık üretir.
Karşılaştırmanın kendisi aileler arası olduğu için yanlılık öldürücüdür, güç
kaybı değil. Üstelik Yol B bol veri bırakıyor: beş ailede toplam ~415 bin
aktivite (kinaz 125.601, GPCR 162.861, proteaz 54.778, iyon kanalı 49.152,
nükleer reseptör 22.689).

**Geri düşme neden kapatıldı:** eşlemesi olmayan hedefler için kırpılmış tam
diziye düşmek, iki temsili aileye bağlı oranlarda karıştırır — yani iki
karıştırıcıdan birini seçmek yerine ikisini birleştirir. Birincil temsil saf
alan; geri düşme ayrı bir ablasyon olarak ölçülür.

**Nerede / Where:** `config/config.yaml: protein`,
`reports/tables/02_representation_decision.md`

### K16. Tautomer adımı korunuyor, paralelleştirilerek
**TR:** Tautomer kanonikleştirme 37,5 ms/molekül (kapalıyken 5,0 ms) ve
moleküllerin %19'unun kanonik SMILES'ini değiştiriyor. Adım korunur,
çok çekirdeğe dağıtılır.
**EN:** Tautomer canonicalisation costs 37.5 ms/molecule against 5.0 without
it, and changes the canonical SMILES of 19% of molecules. Kept, parallelised.

**Neden / Why:** 200 bin molekül için ~2 saat, tautomer olmadan ~17 dakika.
Ama %19 atlanamaz: o moleküller aynı bileşiğin iki kaydı olarak kalır ve R4b
bölmesinin iki tarafına düşebilir — "kimyasal olarak yeni ligand" tanımı
sızdırır. Standardizasyon molekül başına bağımsız olduğu için paralelleştirme
sonucu değiştirmez; maliyet bir kez ödenir ve çıktı diske yazılır.

**Nerede / Where:** `config/config.yaml: molecule.n_workers`

### K17. Deney güven skoru: 8 eşiği etkisiz, 9 bir ablasyon olmalı
**TR:** `confidence_score >= 8` filtresi hiçbir kayıt düşürmüyor. Eşiğin 9'a
çıkarılması yeni bir ablasyon olarak eklendi.
**EN:** The `confidence_score >= 8` filter removes nothing; raising it to 9 is
added as an ablation.

**Ölçüm / Measurement:** Aile sınıfı eşleşen insan tek-protein hedeflerine ait
assay'lerin tamamı 8 veya 9 skoruna sahip (ChEMBL 37: 1.323.461 adet 8,
2.654.404 adet 9). Veritabanının genelinde 0–7 skorlu assay'ler var ama bunlar
tek proteinli insan hedeflerine bağlı değil. Yani `target_type = SINGLE
PROTEIN` kısıtı güven skoru eşiğini zaten içeriyor.

**Neden önemli / Why it matters:** Filtre etkisiz olduğu için kaldırılabilirdi,
ama altındaki ayrım ölçüm kalitesiyle doğrudan ilgili. ChEMBL tanımları:

- **9** — doğrudan tek protein ataması
- **8** — **homolog** tek protein ataması, yani ölçüm hedefin başka bir türdeki
  homoloğu üzerinde yapılmış olabilir

Hedefin organizması insan olarak süzülüyor, ama deneyin homolog üzerinde
yapılmış olması bu süzmeyle engellenmiyor. Bu durumda model, gömdüğü insan
dizisiyle ölçümün yapıldığı proteinin aynı olmadığı kayıtlarla eğitilir —
aileler arası transfer sorusunda gürültü kaynağı. Eşiği 9'a çıkarmak kayıtların
yaklaşık üçte birine mal oluyor; bu bedelin değip değmediği ablasyonla ölçülür.

**Nerede / Where:** `config/config.yaml: filtering.min_assay_confidence_score`

### K18. Çekme tamamlandı — düşürme tablosu
**TR/EN:** `scripts/02_extract.py`, ChEMBL 37.

| # | Adım | Kalan | Düşen |
| --- | --- | --- | --- |
| 1 | Aile eşleşen tüm kayıtlar | 3.977.865 | — |
| 2 | Güven skoru ≥ 8 | 3.977.865 | 0 |
| 3 | Ölçüm türü Ki/Kd/IC50 | 1.643.368 | 2.334.497 |
| 4 | Birim nM | 1.502.340 | 141.028 |
| 5 | Kesin ilişki (=) | 1.095.200 | 407.140 |
| 6 | pChEMBL mevcut | 1.081.431 | 13.769 |
| 7 | Doğrulama bayrağı yok | 1.081.125 | 306 |
| 8 | pChEMBL makul aralıkta | 1.081.069 | 56 |
| 9 | SMILES var | 1.080.040 | 1.029 |
| 10 | Dizi var | 1.080.040 | 0 |

Başlangıcın **%27,2'si** kalıyor. İki adım kaybın neredeyse tamamını
açıklıyor: ölçüm türü süzmesi (2,33 milyon — EC50, Potency, Inhibition gibi
türler) ve sansürlü kayıtların atılması (407 bin). İkisi de tasarımda
gerekçelendirilmiş kararlar; sansürlü bir değer regresyon etiketi değildir.

Çıktılar: 1.080.040 aktivite, 1.259 hedef, **497.867 benzersiz bileşik**,
414.858 alan eşleme satırı.

**Pratik sonuç:** Bileşik sayısı 200 bin tahminimin iki buçuk katı. Tautomer
kanonikleştirmesi tek çekirdekte 497.867 × 37,5 ms ≈ **5,2 saat** demek, yani
K16'daki paralelleştirme bir iyileştirme değil zorunluluk.

**Nerede / Where:** `reports/tables/03_drop_table.md`,
`data/interim/*.parquet`

---

---

## K19 — Molekül standardizasyonu tamamlandı / Standardisation complete

**Karar / Decision:** Kanonik SMILES, tekilleştirmenin anahtarı olarak
doğrulandı.

**Ölçüm / Measurement:** 497.867 bileşik, 15 işlemcide **67,4 dakika**
(ortalama 123 molekül/s). 493.803 kayıt korundu; 4.000 kayıt `too_large`
(>100 ağır atom), 57 kayıt standardizasyon hatası, 7 kayıt `too_small`.

Korunan 493.803 kayıt **487.220 benzersiz moleküle** çöktü: 6.583 kayıt,
tuz/yük/tautomer varyantı olduğu için başka bir kaydın aynısı çıktı. Bu sayı
K16'nın gerekçesinin doğrulanmasıdır — bu 6.583 kayıt `molregno` üzerinden
tekilleştirilseydi R4b bölmesinde aynı molekül iki kimlikle iki yakaya
düşebilirdi.

**Nerede / Where:** `data/interim/compounds_standardised.parquet`

---

## K20 — Tekrarlı alan kopyaları: belirsizliğin kaçırdığım ikinci türü

**Sorun / Problem:** `02_extract.py` içindeki `n_domains_for_activity`
sütununu belirsizlik ölçütü olarak kullanmıştım. Bu sütun **farklı** Pfam
alanlarını sayıyor (`nunique(domain_id)`), dolayısıyla bir bağlanma bölgesinin
iki ayrı alan ailesine eşlenmesini yakalıyor. Ama aynı proteinde **tek alanın
birden fazla kopyasına** eşlenmesini yakalamıyor: gerilim kapılı bir kanalda
dört `Ion_trans` tekrarı, bir JAK'ta iki kinaz alanı vardır ve hepsinin
`domain_id`'si aynıdır.

İlk kurulumda bu kayıtlar "belirsiz değil" sayılıp dört kopyadan biri
`drop_duplicates` ile keyfî biçimde seçilmişti — yani model bir iyon kanalının
gözeneğinin dörtte birini görüyordu.

**Ölçüm / Measurement:** ChEMBL 37'de bu iki türün dağılımı:

| Tür / Form | Aktivite |
| --- | --- |
| Birden fazla alan **ailesine** eşlenen | **0** |
| Tek alanın birden fazla **kopyasına** eşlenen | **18.553** |

Yani fiilen var olan tek belirsizlik türü, kontrolümün kaçırdığı türdü.
Etkisi aile bağımlı:

| Aile | Etkilenen aktivite | Oran |
| --- | --- | --- |
| İyon kanalı | 6.329 / 30.329 | **%20,9** |
| Kinaz | 8.184 / 117.349 | %7,0 |
| Proteaz | 3.239 / 51.512 | %6,3 |
| GPCR | 801 / 161.922 | %0,5 |
| Nükleer reseptör | 0 / 22.677 | %0,0 |

Yayılım **20,9 puan**.

**ChEMBL bunu çözemiyor.** `component_domains` her kopya için kendi
sınırlarıyla bir satır tutuyor; `site_components` ise yalnızca `domain_id`'ye
atıfta bulunuyor, konum bilgisi yok. Kaynak, bölgenin hangi kopyada olduğunu
söylemiyor — belirsizlik indirgenemez.

**Karar / Decision:** Bu aktiviteler düşürülüyor (`drop_ambiguous`). Gerekçe
K15'in argümanının aynısı: keyfî kopya seçimi *sistematik, aile bağımlı bilgi
kaybı* (sapma) üretir; düşürmek *örneklem kaybı* (güç) demektir ve
karşılaştırmanın kendisi aileler arası olduğunda sapma öldürücüdür.

Biyolojik olarak doğru alternatif — kopyaları dizi sırasında birleştirmek, ki
bir kanalı dört tekrarının tamamı temsil eder — **ablasyon 6** olarak
kaydedildi, birincil yol değil: birleşim, etkilenen aktivitelerin %34'ünde
1.050–1.161 aa'ya çıkıyor, yani `esm_max_residues` sınırını yine aşıyor ve
kesmeyi tam da iyon kanalları için geri getiriyor.

**Bedeli dürüstçe / The cost, stated plainly:** Düzeltme, zaten en ince olan
aileyi daraltıyor. İyon kanalı **50 → 35 hedef**, 24.580 → 19.545 çift.
35 hedefle R3 (görülmemiş hedef) iyon kanalları içinde ince kalacak; bu, bölme
aşamasında aile başına rapor edilmeli.

**Nerede / Where:** `scripts/04_build_dataset.py` (`attach_domains`),
`config/config.yaml` (`multi_domain_policy`)

---

## K21 — Veri seti kuruldu / Dataset assembled

**Sonuç / Result:** **283.353 hedef–bileşik çifti**, 565 hedef, 190.339
benzersiz molekül.

| Aile | Çift | Hedef | Bileşik | pChEMBL ortanca | Çift/hedef (ortanca) |
| --- | --- | --- | --- | --- | --- |
| GPCR | 122.142 | 175 | 79.880 | 7,04 | 318 |
| Kinaz | 85.163 | 235 | 55.287 | 6,99 | 130 |
| Proteaz | 39.639 | 89 | 28.304 | 6,80 | 182 |
| İyon kanalı | 19.545 | 35 | 18.756 | 6,20 | 69 |
| Nükleer reseptör | 16.864 | 31 | 12.391 | 6,75 | 238 |

**E4'ün gerekçesi, ölçülmüş hâli:** Aile ortalamaları 6,36 (iyon kanalı) ile
7,07 (GPCR) arasında, **yayılım 0,72 log birim**. Üç RMSE varyantı bu yüzden
gerekli: dışarıda bırakılan aileye geçişte sistematik kayma bu büyüklükte
olacak.

**Ama bu sayı tek başına yanıltıcı ve tezde öyle sunulmamalı.** Aile *içi*
standart sapma 1,21–1,41 log birim, yani aileler arası kaymanın yaklaşık iki
katı. Pratik sonucu şu: ortalama-kaydırma düzeltmesinin kurtarabileceği hata
en fazla 0,72 log birimlik bir bileşendir. R4'te ham RMSE 2,0 çıkarsa, kaymayı
düzeltmek bunu 1,9'a indirir — yani "transfer başarısız" sonucu kaymayla
açıklanamaz. Üç varyantın işi transferi *kurtarmak* değil, başarısızlığın
ölçek kaynaklı mı sıralama kaynaklı mı olduğunu **ayırt etmek**.

**Ölçüm kalitesi / Measurement quality:** 49.424 çiftin birden fazla ölçümü
var; 13.935'i tutarsız olarak işaretlendi (>1,0 log birim yayılım — ablasyon 4
bunları düşürür), 11.691'i farklı ölçüm türlerini karıştırıyor (ablasyon 3).
Alan uzunluğu ortancası 260 aa.

**Nerede / Where:** `data/processed/dataset.parquet`,
`reports/tables/04_dataset_profile.md`,
`reports/tables/05_drop_table_stage2.md`


---

## K22 — MMseqs2 yerine tam hizalama / Exact alignment instead of MMseqs2

**Karar / Decision:** R3 bölmesindeki dizi kimliği, MMseqs2 ile değil **tam
Smith-Waterman** hizalamasıyla hesaplanıyor.

**Gerekçe / Reasoning:** Tasarım belgesi MMseqs2'yi şart koşmuştu. MMseqs2
milyonlarca dizi için doğru araç; burada **565** hedef var ve bu cevabı
değiştiriyor. 565 hedef 159.330 çift demek; ölçtüm, çift başına 2,41 ms, yani
tek çekirdekte 385 saniye, makinenin tamamında bir dakikanın altı.

Bu ölçekte MMseqs2'nin sunduğu şey — hizalamaların çoğunu atlayan k-mer ön
süzgeci — hiçbir şey kazandırmıyor. Karşılığında getirdiği şey ise gerçek: ön
süzgeç, duyarlılık ayarı olan bir sezgisel ve kaçırabileceği çiftler tam da
%40 kimlik eşiğinin hemen üstündeki çiftler. R3'te kaçırılan bir çift, eğitim
hedefine benzer kalmış bir test hedefi demek — yani bölmenin var olma sebebi
olan kaçağın kendisi.

Yan kazanç: boru hattından Windows'a özgü bir ikili kurulumu kalkıyor.

**İki tanım açıkça yazıldı** (evrensel olmadıkları için):
- `identity` = aynı hizalanmış kolon / hizalama uzunluğu (boşluklar dahil)
- `coverage` = hizalanmış kalıntı çifti / **kısa** dizinin uzunluğu

Bir çiftin bağlı sayılması için **ikisinin de** eşiği geçmesi gerekiyor;
yoksa proteinin onda birini kaplayan %95 kimlikli kısa bir motif, iki alakasız
aileyi birbirine zincirler. Bu testle birlikte kayıtlı.

**Kimlik, tam dizi üzerinde değil ALAN üzerinde hesaplanıyor** — çünkü modele
verilen şey alan. İki protein tüm uzunlukları boyunca farklı olup neredeyse
aynı katalitik alanı paylaşabilir; tam dizi üzerinden kümelemek bunları ayrı
hedef sayar ve sonra modele bölmenin iki yakasında aynı girdiyi verir.

**Nerede / Where:** `src/dti/sequences.py`, `config/config.yaml`
(`splits.r3_target`), `requirements.txt` (biopython==1.84)

---

## K23 — Bağlantı türü asimetrisi: hedeflerde tek bağlantı, bileşiklerde Butina

**Karar / Decision:** Hedefler **tek bağlantı** (bağlı bileşenler), bileşikler
**Butina küre dışlama** ile gruplanıyor. Bu asimetri bilinçli ve tezde
belirtilmesi gereken bir sonuç, bir uygulama ayrıntısı değil.

**Neden hedeflerde tek bağlantı:** R3, hiçbir test hedefinin **hiçbir** eğitim
hedefine eşik üstü benzememesini istiyor. Bunu *garanti eden* tek gruplama,
"eşik üstü" grafiğinin bağlı bileşenleridir: iki hedef bağlıysa aynı gruptadır,
dolayısıyla aynı yakaya düşer. Zincirleme (a–b–c'de a ile c benzemez) tek
bağlantıya yapılan olağan itirazdır, ama 565 hedefle gruplar incelenebilir
kalıyor ve burada garanti, derli toplu kümelerden daha değerli.

**Neden bileşiklerde Butina:** Aynı garanti 190.339 ilaç benzeri bileşik için
mevcut değil. 0,4 Tanimoto eşiğinde komşuluk grafiği, bağlı bileşenlerin
kimyasal uzayın büyük kısmını kapsayan tek bir dev bileşene çökeceği kadar
yoğun — o durumda hiçbir bölme mevcut olmaz. Küre dışlama kümeleri derli toplu
tutuyor ama **farklı** kümelerdeki bileşikler arası benzerliğe sınır koymuyor.

**Sonuç, dürüstçe:** R2 ve R4a yalnızca "test bileşiği, hiçbir eğitim
bileşiğinin gelmediği bir kümeden geliyor" garantisini veriyor — R3'ün
garantisinden zayıf. Bunun yeterince sıkı olup olmadığı ampirik bir soru; bu
yüzden kaçak denetimi her rejim için eğitim–test azami Tanimoto'sunu ölçüyor ve
R4b açık bir bölme sonrası süzgeç olarak var. Zayıf garantiyi dürüst kılan şey,
denetim sayısını rapor etmek.

**Nerede / Where:** `src/dti/clustering.py` (modül başlığı bu argümanı
taşıyor), `tests/test_clustering.py`,
`config/config.yaml` (`splits.r2_compound.clustering`)

---

## K24 — 1,8e10 çiftlik Tanimoto geçişi: matris çarpımı olarak GPU'da

**Sorun / Problem:** Bölme kodu 190.339 bileşik üzerinde iki tüm-çiftler
sorusunu cevaplamak zorunda: her bileşiğin eşik üstü kaç komşusu var (Butina'nın
sıralaması için) ve her test bileşiğinin tüm eğitim kümesine azami benzerliği ne
(R4b süzgeci ve kaçak denetimi için). Bu 190.339² / 2 = **1,8e10 çift**. Yoğun
matris imkânsız (3,6e10 float32 = 145 GB) ve RDKit'in toplu benzerliği üzerinden
Python döngüsü günler sürer.

**Karar / Decision:** İki bit kümesinin kesişimi bir iç çarpımdır, dolayısıyla
tüm geçiş tek bir büyük fp16 matris çarpımı — 7,4e13 çarp-topla, RTX 4050'nin
dakikalar içinde yaptığı bir iş. `molecules.tanimoto_matrix` yoğun ve apaçık
doğru referans uygulaması olarak kalıyor; `src/dti/similarity.py` hızlı olan.

**fp16 aritmetiğini güvenli kılan iki ayrıntı:**

1. ECFP4 parmak izlerinde 2048 bitten 30–80'i kurulu ve fp16, 2048'in altındaki
   tam sayıları **tam** temsil ediyor. Yani kesişim ve popcount değerleri tam;
   yalnızca son bölme yaklaşık.
2. Eşik testleri bölmeyi tamamen atlıyor. `sim >= c` şuna dönüştürüldü:
   `inter * (1 + c) >= c * (pq + pr)` — yalnızca tam sayıları karşılaştırıyor.
   Tam eşiğin üstünde oturan bir benzerlik bu yüzden tam aritmetikteki gibi
   çözülüyor. Bu önemli: eşik bir ablasyon parametresi ve sınırdaki bir çift
   koşular arasında yakasını değiştirmemeli.

**Doğrulama / Verification:** `tests/test_similarity.py` tiled GPU yolunu yoğun
referansa karşı sınıyor — yedi farklı eşikte komşu sayıları birebir eşit, azami
benzerlikler 1e-3 toleransında, karo sınırları (QUERY_TILE=1, REF_CHUNK=2'ye
indirilerek) cevabı değiştirmiyor, tam eşik üstündeki çift doğru çözülüyor,
sıfır parmak izi 0/0 birleşimi üzerinden her şeye benzemiyor, ve CPU ile GPU
yolları aynı sonucu veriyor. 17 test.

**Nerede / Where:** `src/dti/similarity.py`, `tests/test_similarity.py`


---

## K25 — Kaçak denetimi metriği bozuktu / The audit metric was broken

**Sorun / Problem:** Kaçak denetiminin ilk koşusu **her rejim için** azami
eğitim–test dizi kimliğini 1,000 raporladı — hiçbir hedefin iki yakada
bulunmadığı R3 dahil (`shared_targets = 0` ile doğrulandı). Yani sorun
bölmede değil, metrikte.

**Sebep / Cause:** Kimliği yerel hizalama üzerinden tanımlamıştım
(`aynı kolon / hizalama uzunluğu`). Smith-Waterman en yüksek puanlı parçayı
bulur; iki alakasız protein kısa bir motif paylaşıyorsa, dizinin %2–10'unu
kaplayan bir pencerede %70–100 "kimlik" döner. Ölçtüm: farklı hedef
gruplarında olup kimliği ≥0,40 çıkan 39.755 çift vardı ve kapsamaları
0,024–0,096 aralığındaydı. Bu bir motif eşleşmesi, protein benzerliği değil.

Kümeleme bunu doğru ele alıyordu (kapsama ≥0,80 şartı vardı); hatalı olan
denetimdi, çünkü kimliği koşulsuz raporluyordu.

**Karar / Decision:** Üçüncü bir ölçü eklendi ve birincil hâline geldi:

    identity_over_shorter = aynı kalıntı sayısı / KISA alanın uzunluğu

Bu ölçünün motif açığı yapısal olarak yok: 12 kalıntılık bir motif, 250
kalıntılık bir alanın %40'ını oluşturamaz. `tests/test_sequences.py` tam bu
iddiayı sınıyor — 120'mer iki alakasız dizi, paylaştıkları 12 kalıntılık motif
sayesinde yerel hizalama kimliğinde >0,80 alırken kısa-dizi kimliğinde <0,20
alıyor.

**İkinci hata, ilkini düzeltirken ortaya çıktı.** Kümelemeyi eski tanımla
(kimlik + kapsama), denetimi yeni tanımla bıraktığımda R3 test hedeflerinin
**%10,2'si** eşik üstü göründü. Bu bir kaçak değil, iki tanımın "aynı protein"
konusunda anlaşmazlığıydı. Tek tanıma indirdim: kümeleme de denetim de
`identity_over_shorter` kullanıyor. Sonuç, R3'te azami kimlik **0,398** ve
eşik üstü hedef oranı **%0** — garanti artık inşa gereği sağlanıyor ve denetim
bunu doğruluyor.

Eski iki eşikli tanım ablasyon olarak kaldı: 206 grup yerine 183 grup veriyor.

**Nerede / Where:** `src/dti/sequences.py`, `src/dti/leakage.py`,
`src/dti/clustering.py`, `tests/test_sequences.py`,
`config/config.yaml` (`splits.r3_target.identity_definition`)

---

## K26 — Bölmeler kuruldu ve R2'nin zayıflığı ölçüldü

**Gruplama / Grouping:**

| | Grup | En büyük | Ortanca | Tekil |
| --- | --- | --- | --- | --- |
| Bileşik kümeleri (Butina, 0,4) | 13.056 | 1.378 | 3 | 4.354 (%33,3) |
| Hedef grupları (tek bağlantı, 0,4) | 183 | 48 | 1 | 98 (%53,6) |

Kümeleme korkumu boşa çıkardı: 0,4 eşiğinde kimyasal uzay tek dev bileşene
çökmedi, 13.056 küme çıktı ve en büyüğü bileşiklerin yalnızca %0,7'si.
(Koşunun başında %14'te 81 küme görünmesi yanıltıcıydı — küre dışlama en yoğun
bileşiklerden başladığı için ilk kümeler doğal olarak en büyükleri.) 1,8e10
çiftlik geçiş GPU'da **0,5 dakika** sürdü.

**Asıl bulgu — R2 iddia ettiği kadar zor değil:**

| Rejim | Eğitim–test Tanimoto ortanca | p95 | Eşik üstü test bileşiği |
| --- | --- | --- | --- |
| R1 (rastgele) | 0,886 | 1,000 | %99,4 |
| **R2 (görülmemiş bileşik)** | **0,548** | **0,823** | **%81,7** |
| R3 (görülmemiş hedef) | 0,443 | 1,000 | %64,0 |
| R4a (aile dışı) | 0,377–0,417 | 0,670–1,000 | %39,1–56,6 |
| R4b (aile dışı + kimyasal yeni) | 0,341–0,345 | 0,392–0,393 | **%0,0** |

R2'de test bileşiklerinin **%81,7'si** eğitim kümesinde ≥0,40 Tanimoto'da bir
komşuya sahip, ortanca benzerlik 0,548. Beş tohumda oran 0,805–0,828, yani
bu bir tohum tesadüfü değil. K23'te teorik olarak öngördüğüm zayıflık —
Butina'nın kümeler *arası* benzerliğe sınır koymaması — nicel hâliyle burada.

**Bunun tez için anlamı:** Literatürde "zor bölme" olarak sunulan kümeleme
tabanlı ayırma, bu ölçüyle neredeyse hiç zor değil. R2 skoru "görülmemiş
kimyada başarı" olarak okunamaz; okunabilecek şey "görülmemiş *kümede*
başarı"dır ve bu çok daha zayıf bir iddia. Denetim tablosu olmadan bu ayrım
görünmez olurdu. R4b'nin %0'ı ise bölme sonrası açık süzgecin işe yaradığını
gösteriyor — azami benzerlik 0,398–0,399, yani eşiğin hemen altında, tam
beklendiği gibi.

**R4b ne kadarını atıyor:** Aile dışı test verisinin yaklaşık yarısı kimyasal
olarak tanıdık çıkıyor.

| Aile | R4a test | R4b test | Atılan |
| --- | --- | --- | --- |
| Kinaz | 85.163 | 50.691 | %40 |
| GPCR | 122.142 | 61.746 | %49 |
| Proteaz | 39.639 | 21.912 | %45 |
| Nükleer reseptör | 16.864 | 9.685 | %43 |
| İyon kanalı | 19.545 | 8.645 | %56 |

Beş ailenin hepsi `r4b_min_test_records: 200` eşiğinin çok üstünde kalıyor
(en küçüğü 8.645), yani hiçbir aile R4b'de puanlanamaz duruma düşmedi.

**Hedef grubu başına eşik aşımı:** Gruplar bölündüğü için oranlar yaklaşık.
R3'ün test oranı tohuma göre %15,4–24,3 arasında oynuyor (en büyük hedef grubu
48 hedef taşıyor, bu da tek bir grubun oranı aşırtmasına yetiyor). R4'te test
oranı zaten ailenin boyutuna eşit: GPCR'da %43,1, nükleer reseptörde %6,0.
Bunlar seçilmiş değil, verinin kendisi.

**Aynı molekül sayısı — hangi rejimde sıfır olmalı:** R2 ve R4b'de sıfır,
ölçüldü ve sıfır. Diğerlerinde sıfır **olmaması doğru**: R1 iyimser taban
çizgisi; R3 hedefleri dışarıda bıraktığı için aynı bileşik farklı proteinlere
karşı iki yakada görünür (4.937 molekül); R4a bir aileyi dışarıda bıraktığı
için hem kinaza hem GPCR'a ölçülmüş promiskü bileşikler iki yakada yer alır
(186–3.547 molekül, aileye göre). Denetim tablosunun ilk sürümü bunu "hata"
diye etiketliyordu; düzeltildi.

**Nerede / Where:** `data/splits/` (65 dosya: 13 rejim × 5 tohum),
`reports/tables/06_splits.md`, `reports/tables/07_leakage_audit.md`,
`data/interim/leakage_audit.parquet`


---

## K56 — Güven skoru 8 vs 9: soru çözüldü, eşik fiilen zaten 9

**Soru / Question:** Devir notu §2.3 ve v2 tasarımının açık soruları, mevcut
`min_assay_confidence_score: 8` eşiğinin homolog atamaları içerip içermediğini
yerel ChEMBL 37 kopyasında doğrulamayı istiyordu. Rev2'deki gerekçe "deneyin
tek bir proteine atandığı" diye yazılmıştı; ikincil kaynaklar 9'un doğrudan,
8'in homolog atama olduğunu söylüyordu.

**ChEMBL'in kendi tanımları** (`confidence_score_lookup` tablosu, ikincil
kaynak değil):

| Skor | target_mapping | Açıklama |
| --- | --- | --- |
| 7 | Protein complex | Direct protein complex subunits assigned |
| **8** | **Homologous protein** | **Homologous single protein target assigned** |
| **9** | **Protein** | **Direct single protein target assigned** |

İkincil kaynak doğruydu ve rev2'nin gerekçesi eksikti: 8 gerçekten tek bir
proteine atama demek, ama atanan protein insan hedefinin **başka bir türdeki
homoloğu** olabilir. Yani modele gömdüğümüz insan dizisiyle ölçümün yapıldığı
protein aynı olmayabilir.

**Süzülmüş aktivite düzeyinde dağılım:**

| Skor | Aktivite | Hedef | Bileşik |
| --- | --- | --- | --- |
| 8 (homolog) | 340.341 (%31,5) | 843 | 167.720 |
| 9 (doğrudan) | 739.699 (%68,5) | 1.050 | 375.976 |

**Beklenmedik bulgu — eşik zaten 9.** Nihai veri setine etkisini ölçtüğümde
eşiği 9'a çekmenin **sıfır** çift kaybettirdiği çıktı: 283.353 çiftin %100'ü,
565 hedefin tamamı korunuyor. Sebebini aradım ve mekanizma şu:

| Skor | Aktivite | Alan eşlemesi olan | Oran |
| --- | --- | --- | --- |
| 8 | 340.341 | **0** | **%0,0** |
| 9 | 739.699 | 383.789 | %51,9 |

**ChEMBL `predicted_binding_domains`'i yalnızca doğrudan (skor 9) atanmış
deneyler için hesaplıyor.** Beş ailenin hepsinde skor-8 aktivitelerinin alan
eşlemesi oranı tam olarak %0. Dolayısıyla K15'te alınan bağlanma alanı temsili
kararı, farkında olmadan güven eşiğini de 9'a çekmiş: homolog kayıtların
tamamı güven süzgeci tarafından değil, **alan süzgeci** tarafından elenmiş.

Bu, K17'de kaydettiğim "güven süzgeci hiçbir şey düşürmüyor" bulgusunun daha
derin sebebi. K17 doğruydu ama eksikti: süzgeç `target_type = SINGLE PROTEIN`
kısıtı yüzünden değil, alan eşlemesi yüzünden etkisiz.

**KARAR (15 Kasım 2026): eşik 9'a çekildi.** Aşağıdaki öneri kabul edildi ve
`config/config.yaml` güncellendi; veri hattı yeniden koşturuldu.

### Yeniden koşturmanın sonucu

Nihai veri seti **birebir aynı** kaldı — bu sadece satır sayısı eşitliği değil,
`DataFrame.equals()` düzeyinde aynılık ve aynı satır sırası (sıra hash'i
`600a5799642cbfa0532d6f33`, öncesi ve sonrası). Bu kontrol zorunluydu: 65 bölme
dosyası veri setine **satır indeksiyle** atıf yapıyor, dolayısıyla satır sırası
değişseydi bütün bölmeler sessizce başka çiftlere işaret ediyor olacaktı.

Sonuç olarak **yeniden üretilmesi gereken hiçbir aşağı akış çıktısı yok**:
65 bölme dosyası, `06_splits.md` ve `07_leakage_audit.md` geçerli;
`04_dataset_profile.md` bit düzeyinde değişmedi.

Değişen iki tez tablosu:

| Tablo | Ne değişti |
| --- | --- |
| `03_drop_table.md` | Güven süzgeci artık **1.323.461** kayıt düşürüyor (önce 0). Son kalan 1.080.040 → **739.699**; başlangıcın %27,2'si değil **%18,6'sı** |
| `05_drop_table_stage2.md` | İlk iki satır girdi sayısına göre kaydı; "alan eşlemesi olan kayıtlar" satırı yine **360.616** |

O son sayı mekanizmanın bağımsız üçüncü doğrulaması: girdi 1.080.040'tan
739.699'a inerken alan eşlemesi olan kayıt sayısı değişmedi, çünkü düşen
340.341 kaydın hiçbirinde alan eşlemesi yoktu.

**Yan kazanç:** düşürme tablosu artık daha bilgilendirici. Önceki hâlinde güven
satırı 0 düşürüyor görünüyordu ve okuyucuya hiçbir şey söylemiyordu; şimdi
homolog kayıtların açıkça elendiği görülüyor.

**Ara dosya hizalaması — yapıldı.** Yeniden koşturmanın ardından
`compounds_standardised.parquet` eski çalıştırmadan 497.867 satır taşıyordu,
`compounds.parquet` ise 375.976'ya inmişti. Birleştirme aktiviteler üzerinden
yürüdüğü için fazlalık zararsızdı, ama dosya girdisiyle uyuşmuyordu;
`03_standardise_molecules.py --force` ile yeniden üretildi (48,7 dakika,
15 işlemci):

| | Eşik 8 (önce) | Eşik 9 (sonra) |
| --- | --- | --- |
| Girdi bileşiği | 497.867 | 375.976 |
| Korunan | 493.803 | 372.406 |
| Benzersiz molekül | 487.220 | 368.307 |
| `too_large` | 4.000 | 3.522 |

Veri seti bu üçüncü koşudan sonra da **birebir aynı** (aynı sıra hash'i,
`equals()` True) ve yeniden üretilen `04_dataset_profile.md` ile
`05_drop_table_stage2.md` **bayt düzeyinde** değişmedi — yani bu adım izlenen
hiçbir dosyayı değiştirmedi, sadece ara dosyaları girdileriyle hizaladı.
Boru hattı artık baştan sona tek bir eşikle tutarlı.

### Özgün öneri ve gerekçesi

`min_assay_confidence_score` **9'a çekilsin.**
Gerekçe, bugün hiçbir şeyi değiştirmemesi değil — asıl gerekçe ileriye dönük:

1. Mevcut davranış bir *kaza*; config 8 diyor, veri 9. Config'i 9 yapmak,
   davranışı kasıtlı hale getirir ve yanlış okunmasını engeller.
2. `fallback_to_full_sequence` ablasyonu açılırsa ya da v2'nin **Aşama 2**
   kapsamına (tüm insan tek-protein hedefleri) geçilirse, alan süzgeci
   gevşeyecek ve eşik 8 kaldığı sürece homolog kayıtlar **sessizce** veri
   setine girecek. Ürün bir hedefe bağlanma tahmini dağıttığı için bu, kalite
   beyanını fark edilmeden bozar.
3. Maliyeti ölçüldü: bugün sıfır. Veri hattı yeniden koşturulmasını
   gerektirmiyor.

Eşik 8'de bırakılırsa gereken şey: homolog/doğrudan farkının tek tablo olarak
raporlanması ve her kaydın `confidence_score` alanının veri setinde taşınması.

**Nerede / Where:** `config/config.yaml` (`filtering.min_assay_confidence_score`),
ölçüm script'leri oturum çalışma alanında; sayılar bu kayıtta.


---

## K57 — Gömmeler çıkarıldı; CLS havuzlama mean'den güçlü çıktı

**Ne yapıldı:** ChemBERTa-2 ve ESM-2 650M gömmeleri sabitlenmiş revizyonlarla
bir kez çıkarılıp diske yazıldı (`scripts/06_extract_embeddings.py`).

| Kol | Model | Girdi | Boyut | Süre | Kesme |
| --- | --- | --- | --- | --- | --- |
| Protein | `esm2_t33_650M_UR50D` @ `08e4846e5371` | 565 alan | 1280 | 0,4 dk | **0** |
| Molekül | `ChemBERTa-77M-MTR` @ `66b895cab8ad` | 190.339 SMILES | 384 | 0,7 dk | **0** |

Toplam 1,1 dakika — tahmin ettiğim 2–3 saatin çok altında. Azami token sayısı
protein kolunda 588 (586 kalıntı + 2 özel), molekül kolunda 189; ikisi de
sınırın altında, yani **hiçbir girdi kırpılmadı**.

### Havuzlamada üç sessiz tuzak (hepsi teste bağlandı)

Gömmeler bir kez yazılıp her model, her rejim ve her tohum tarafından okunduğu
için buradaki bir hata hiçbir yerde çökmez — sadece bütün sayıları dizi
uzunluğuyla ilişkili biçimde biraz yanlış yapar ve aşağı akışta tespit edilemez.

1. **Maskesiz ortalama.** Dolgu pozisyonlarını ortalamaya katmak, bir molekülün
   gömmesini toplu işindeki en uzun moleküle bağımlı kılar. Kısa girdiler en
   çok bozulur, yani hasar kimyasal bir özellikle ilişkili olur. Her ortalama
   maskeli.
2. **Özel token'lar ortalamanın içinde.** ESM-2 diziyi `<cls>`/`<eos>`,
   ChemBERTa `<s>`/`</s>` ile sarıyor. Bunları kalıntı ortalamasına katmak kısa
   alanları uzunlardan daha fazla seyreltir — yine uzunlukla ilişkili bir
   yanlılık, ve alan uzunluğu aileler arasında sistematik olarak farklı.
   `mean` yalnız **içerik** token'larını ortalıyor ve bunları sabit konumlarla
   değil tokenizer'ın kendi `special_tokens_mask`'iyle belirliyor.
3. **`pooler_output`.** `AutoModel` her iki kontrol noktasına da bir pooler
   başlığı ekliyor ve ikisinde de bu başlık **rastgele ilkleniyor** —
   transformers yüklemede bunu söylüyor. `pooler_output` okunsaydı sonuç
   dizinin rastgele bir izdüşümü olurdu: sonlu, doğru şekilde, farklı girdiler
   için farklı. Yani tamamen normal görünen bir çöp. Her yerde
   `last_hidden_state` okunuyor.

Havuzlama float16 modelden çıkan değerleri **float32'ye alarak** hesaplıyor;
birkaç yüz float16 değeri toplamak görünür hata biriktiriyor ve diske yazılıp
her yerde yeniden kullanılan sayı bu.

### Sinyal kontrolü — birim testlerin kanıtlayamadığı şey

Birim testler havuzlama aritmetiğinin doğru olduğunu kanıtlıyor; diskteki
dizilerin beklediğimiz modelden geldiğini ya da temsilin çökmediğini
kanıtlayamıyor. Ölçülenler:

- **Çökme yok.** 2.000 rastgele molekülün 2.000'i farklı satır; kosinüs
  benzerliği ortanca 0,889, p5 0,666, p95 0,947.
- **Protein kolu aile yapısını kurtarıyor.** Aile içi kosinüs ortanca 0,871,
  aileler arası 0,782 (fark +0,089, Mann-Whitney p≈0). **Aile hiçbir zaman
  modele girdi olmadı** — bu, temsilin özelliği, etiketlerin değil.
- Aile içi benzerlik aileye göre çok değişiyor: nükleer reseptör 0,963,
  kinaz 0,890, proteaz 0,873, GPCR 0,852, **iyon kanalı 0,709**. İyon
  kanallarının yapısal olarak en heterojen sınıf olması, "yardımcı altbirimler
  ailede kalmalı mı" açık sorusuyla doğrudan ilgili.

### Beklenmedik bulgu: CLS, mean'in iki katı kimyasal sinyal taşıyor

Molekül gömmesi kosinüsünün ECFP4 Tanimoto ile Spearman korelasyonu:

| Havuzlama | Spearman(Tanimoto, kosinüs) |
| --- | --- |
| `mean` | 0,217 |
| **`cls`** | **0,437** |

Aynı molekülde mean ile cls arasındaki kosinüs 0,243, yani bunlar gerçekten
farklı temsiller. Config `pooling: "mean"` diyor; bu proxy'de CLS iki kat
güçlü.

**Ama bu "CLS daha iyi" demek değil ve öyle sunulmamalı.** ECFP4 Tanimoto bir
vekil ölçüt; parmak iziyle daha çok korele olan bir temsil sadece daha
*parmak izi gibi* olabilir — ki o zaten M0'ın işi. Asıl soru hangisinin
pChEMBL'i daha iyi tahmin ettiği ve bunun cevabı başlığı eğitmek.

**Karar:** E6 havuzlama ablasyonu, v2'de kesilen ablasyonların aksine **geri
geliyor** — çünkü maliyeti yok. İki dizi de diskte (aynı ileri geçişten
çıktılar, ~150 MB fazladan yer), başlık aynı, tek değişen girdi dizisi. M1
eğitilirken iki havuzlama da koşulur ve seçim **doğrulama kümesinde** yapılır.
v2'deki kesme gerekçesi hesap maliyetiydi; burada hesap maliyeti dakikalar.

### 7. aşama için not: ölçek farkı

Norm ortancaları: `molecule_mean` 9,67, `molecule_cls` 2,67,
`protein_mean` 5,32, `protein_cls` 10,02. 384 boyutlu molekül vektörüyle 1280
boyutlu protein vektörü yan yana eklenecekse, başlığın girdilerini
standartlaştırması gerekiyor — yoksa büyük normlu kol baskın gelir ve bu bir
mimari tercih değil, kaza olur.

**Nerede / Where:** `src/dti/embeddings.py`, `tests/test_embeddings.py`
(12 test), `scripts/06_extract_embeddings.py`,
`data/embeddings/manifest.json`, `config/config.yaml`
(`models.m1_frozen_lm.batch_size_embedding_chem`)


---

## K58 — Ölçüm envanteri: tek model kalıyor, ama 0,72 yayılımı biyoloji değil

**Soru (K41/K55):** Süzgeç Ki, Kd ve IC50'yi birlikte alıp pChEMBL ekseninde
birleştiriyor. Üçü aynı şeyi ölçmüyor — Kd bağlanma afinitesi, Ki inhibisyon
sabiti, IC50 belirli bir deney koşulundaki yarı maksimum inhibisyon derişimi.
Karışım savunulabilir mi, yoksa Ki/Kd ayrı model mi almalı?

**Önceden sabitlenen karar kuralı:** Ortanca *eşleştirilmiş* fark 0,5 log
birimi aşarsa karışım sistematik kayma taşıyor sayılır ve Ki/Kd-yalnız model
tek ablasyon olarak geri gelir. Eşiğin gerekçesi aile içi standart sapmanın
(1,21–1,41) ve aileler arası yayılımın (0,72) büyüklüğü. **Eşik veriye
bakılmadan sabitlendi** (E3/K31 mantığı).

### Ölçüm 1 — eşleştirilmiş kayma

Hem bağlanma hem fonksiyonel ölçümü olan **11.235 çift** üzerinde, eşleştirilmiş
tasarımla (çiftin kendisi kontrol edilerek):

| Ölçüt | Değer |
| --- | --- |
| Ortanca fark (IC50 − Ki/Kd) | **−0,480** |
| Ortalama fark | −0,497 |
| Çeyrekler arası | −1,040 … 0,000 |
| Wilcoxon p | ~0 |

**Karar: eşik aşılmadı, tek model kalıyor.** Ama bunu temiz bir geçiş olarak
sunmak yanlış olur: **−0,480, eşiğin 0,02 altında.** Kuralı önceden
sabitlediğim için sonucu kabul ediyorum — eşiği sonradan oynatmak kuralın var
olma sebebini yok eder — ama sınırda olduğu tezde yazılmalı.

Kaymanın **yönü teorinin öngördüğü yönde**: Cheng-Prusoff ilişkisi gereği
IC50 ≥ Ki, yani pIC50 ≤ pKi. Beş ailenin hepsinde fark negatif. Bu, farkın
rastgele uyuşmazlık değil **gerçek bir ölçek farkı** olduğunu doğruluyor.

### Ölçüm 2 — kuralın kapsamadığı şey

Aynı iki ölçüm ikinci bir şey ima ediyor ve karar kuralı bunu sormuyordu.
**IC50 oranı aileye göre dramatik biçimde değişiyor:**

| Aile | IC50 % (aktivite) | Eşleştirilmiş kayma | Doğan sapma |
| --- | --- | --- | --- |
| GPCR | 33,2 | −0,530 | −0,157 |
| Proteaz | 70,8 | −0,305 | −0,207 |
| İyon kanalı | 77,3 | −0,600 | −0,460 |
| Nükleer reseptör | 81,2 | −0,545 | −0,429 |
| Kinaz | 86,6 | −0,300 | −0,256 |

IC50 oranının yayılımı **53 puan**. Sistematik bir kayma, aile bağımlı
oranlarda veriye gömülüyorsa sonuç bir karıştırıcıdır.

**Ölçüm türü sabit tutulduğunda yayılım:**

| Alt küme | Çift | Aileler arası yayılım |
| --- | --- | --- |
| Tümü | 283.353 | **0,716** |
| Yalnız IC50 | 163.999 | 0,775 |
| Yalnız Ki/Kd | 109.018 | **0,452** |

Yalnız ölçüm karışımından doğan sapmaların yayılımı 0,303 log birim, yani
gözlenen 0,716'nın **%42'si**.

**Sıralama kararlı değil — somut kanıt.** Bütün çiftlerde iyon kanalları en
düşük ortalamaya sahip aile (6,357). Ki/Kd-yalnız çiftlerde **7,050'ye
çıkıyor**, yani neredeyse en yükseğe. Kinaz ters yönde hareket ediyor
(6,924 → 6,797, en düşük oluyor). Nükleer reseptör en yükseğe çıkıyor (7,249).

### Bunun değiştirdiği şey

**Değişmeyen:** E4'ün üç RMSE varyantı hâlâ gerekli. Model gerçekten 0,72 log
birimlik bir yayılımla karşılaşıyor; o yayılımın sebebi ne olursa olsun
dışarıda bırakılan aileye geçişte sistematik kayma yapacak.

**Değişen: sebebin ne olduğu.** K21'de bu yayılımı ailelerin pChEMBL
dağılımlarının farklı olmasına bağlamıştım. Ölçüm gösteriyor ki yayılımın
büyük kısmı ailelerin biyolojik olarak farklı bağlanması değil, **farklı
deneylerle ölçülmüş olmaları**. `reports/tables/04_dataset_profile.md` bu
uyarıyı taşıyacak şekilde güncellendi.

**Tezde kurulamayacak cümle:** "X ailesi daha zayıf/güçlü bağlanıyor."
**Kurulabilecek cümle:** "X ailesinin pChEMBL dağılımı daha düşük, ve bunun
yaklaşık yarısı ölçüm türü bileşiminden geliyor."

### Ki/Kd-yalnız veri setinin maliyeti (ödenmedi, kayıt için)

119.354 çift (%42,1), 374 hedef — yani 283.353 çift ve 565 hedefin karşılığında
%58 veri ve 191 hedef kaybı. Kayma eşiği aşsaydı bu bedel ödenecekti.

### Deneysel heterojenlik (K55)

49.424 çiftin tekrarlı ölçümü var. Bunların tekrarları büyük ölçüde **farklı
deneylerden** geliyor, yani aynı pChEMBL değeri aynı deney bağlamından
gelmiyor. 13.935 çift tutarsız işaretli (>1,0 log yayılım), 11.456 çift ölçüm
türü karıştırıyor. Ayrıntı raporda.

### Sıradaki aşamaya etkisi

7. aşama **tek kez** koşacak — envanterin asıl amacı bu riski kapatmaktı ve
kapandı. Ek olarak değerlendirmede `assay_types` kırılımının taşınması
gerekiyor: sonuçlar ölçüm türüne göre ayrıştırılabilir olmalı, yoksa bir
rejimdeki başarı farkının ölçüm bileşiminden mi geldiği söylenemez.

**Nerede / Where:** `scripts/06b_measurement_inventory.py`,
`reports/tables/08_measurement_inventory.md`,
`scripts/04_build_dataset.py` (profil uyarısı)


---

## K59 — Taban çizgileri kuruldu: protein kolu görülen hedefi ezberliyor, görülmemişte çöküyor

**Ne yapıldı:** B1 (hedef ortalaması), B2 (yalnız ligand) ve B3 (yalnız
protein) 13 rejim × 5 tohum = 65 bölme üzerinde, her rejimde **yeniden fit
edilerek** kuruldu ve **doğrulama** kümesinde değerlendirildi.

**Test kümesi açılmadı.** `training.test_set_locked` bir taahhüt; script'te
kurala bağlandı: `--test` tek başına reddediliyor, `--unlock-test-set-i-mean-it`
de gerekiyor. Böylece test kümesini açmak varsayılan değil, kabuk geçmişinde
görünen bilinçli bir eylem.

### Tasarım: B2 ve B3 neden gömme üzerine kuruldu

B2 ve B3, M1'in kullanacağı donuk gömmelerin üzerine ridge regresyon — yani
M1'in iki kolundan birini kapatmış hâli. Bunun sebebi, M1'in bu ikisinin
iyisine göre avantajının tam olarak **etkileşimi modellemenin değeri** olması:
bir DTI modelinin iddia ettiği ve aslında yapmaması en kolay olan şey. Bai ve
ark. bunu adıyla koyuyor: ilacın ya da hedefin tek başına çağrışımı öngörü
gücü taşır, yani model hiçbir etkileşim öğrenmeden iyi skor alabilir.

### Kesin bir hesap kısaltması (test edildi)

B2 ve B3 tek bir tarafa baktığı için özellik matrislerinde en fazla molekül
başına (190.339) ya da hedef başına (565) bir farklı satır var; eğitim
bölmesinde ise ~200.000 satır. Kareli kayıpta ikisi eşdeğer: satırlar üzerindeki
toplam, grup ortalamaları üzerinde ağırlıklı bir toplam artı katsayılardan
bağımsız bir grup-içi terime ayrışıyor. Ridge cezası veriye bağlı olmadığı için
bu düzenlileştirmeyle de geçerli. **B3 böylece 200.000 satır yerine 565 satır
fit ediyor.** Bu bir kesinlik iddiası olduğu için doğrudan karşılaştırmayla
test edildi (`test_group_aggregation_is_exact_against_the_direct_fit`),
dengesiz grup boyutlarıyla — eşit boyutlarda ağırlıklar etkisiz kalır ve test
ağırlıklar yok sayılsa bile geçerdi.

### Sonuçlar (doğrulama kümesi, tohumlar arası ortalama)

| Rejim | B1 | B2 | B3 | B1 geri düşme |
| --- | --- | --- | --- | --- |
| R1 | **1,166** | 1,206 | 1,169 | %0 |
| R2 | **1,218** | 1,245 | 1,223 | %0 |
| R3 | **1,309** | 1,317 | 1,583 | **%100** |
| R4* (aile içi) | 1,144–1,181 | 1,180–1,227 | 1,146–1,182 | %0 |

### Üç bulgu

**1. B3, görülen hedeflerde B1'e eşit — protein kolu ezberliyor.** R1'de B1
1,166, B3 1,169; fark gürültü düzeyinde. B3'ün 565 farklı girdi üzerinde ridge
ile yaptığı şey pratikte hedef ortalamasını geri kurmak. Bu, protein
temsilinin bir şey *anladığının* kanıtı değil — yalnızca hedefi tanıdığının.

**2. Görülmemiş hedefte protein kolu çöküyor.** R3'te B3 RMSE **1,583**, sabit
tahmin yapan B1'in (**1,309**) belirgin biçimde **altında**, Pearson
**0,026 ± 0,063** — yani sıfır. ESM-2 dizi gömmesi, eğitimde görülmemiş bir
proteine aktarılabilir hiçbir sinyal taşımıyor. Bir regresyon modelinin sabit
tahminden kötü olması tahminlerin korelasyonsuz biçimde değişmesinden gelir:
model ekstrapole ediyor ve yanlış ekstrapole ediyor.

Bu, projenin merkezindeki sorunun taban çizgisi düzeyinde zaten görünür hâle
gelmesi demek. M1'in R3'te B1'i geçmesi, protein kolunun bir şey öğrendiğinin
**tek** kanıtı olacak.

**3. Ligand kolu tek başına küçümsenmeyecek kadar güçlü.** B2 Pearson R1'de
0,329, R2'de 0,266, R3'te 0,159. Literatürdeki uyarı bu veri setinde de
geçerli, ve M1'in B2'yi geçmesi ligand yanlılığından fazlasını yaptığının
kanıtı olacak.

### Raporlama kusuru, bulunup düzeltildi

Tablonun ilk hâli **R4 satırlarını transfer ölçüyormuş gibi sunuyordu** ve
sayılar R1'e çok benzediği için "aile dışı genelleme kolay" diye okunabilirdi.
Bu yanlış: **R4'ün doğrulama kümesi dışarıda bırakılan aileden değil, eğitim
ailelerinden geliyor.** Bu bilinçli bir karar — dışarıda bırakılan aileden
alınacak bir doğrulama kümesi o aileyi model seçimine sızdırırdı, ki R4'ün
yapmaması gereken tek şey bu.

Kanıt tablonun kendisinde: R4'te B1'in geri düşme oranı %0 (doğrulama
hedeflerinin hepsi eğitimde görülmüş) ve **R4a ile R4b satırları birebir
aynı**, çünkü R4b süzgeci yalnız test kümesini süzüyor. Rapora bu uyarı
belirgin biçimde eklendi: R4 satırları aile içi performans, aile dışı zorluk
ancak test kümesi açıldığında görünecek.

**Yan sonuç:** R3, zorluğunun doğrulama kümesinde görünen **tek** rejim —
çünkü hedef gruplarını eğitim, doğrulama ve testten birlikte dışarıda
bırakıyor. R2 de bileşik kümelerini öyle bırakıyor ama hedefler paylaşıldığı
için B1 orada hâlâ çalışıyor.

**Nerede / Where:** `src/dti/baselines.py`, `tests/test_baselines.py` (9 test),
`scripts/07_baselines.py`, `reports/tables/09_baselines.md`,
`data/interim/baseline_runs.parquet`


---

## K60 — M0 kuruldu: hedef görüldüğü her yerde tabanı eziyor, görülmediği yerde kaybediyor — ve kayıp seviyeden

**Ne yapıldı:** M0 (ECFP4 2.048 bit + amino asit kompozisyonu 20 + 3-mer
frekansları 8.000 → LightGBM) 13 rejim × 5 tohum = 65 bölme üzerinde
eğitildi ve **doğrulama** kümesinde değerlendirildi. Tasarım matrisi
283.353 × 10.068, satır başına ~321 sıfırdan farklı değer, 377 MB;
bir kez kurulup 65 kez satır dilimlendi. Bölme başına ~1,7 dakika,
toplam 110 dakika. Test kümesi açılmadı.

### Üç tasarım kararı

**Sözlük veriden türetilmiyor.** 3-mer sözlüğü, gözlenen 7.895 değil,
olası **20³ = 8.000**'in tamamı. Veriden türetmek özellik uzayını test
hedeflerinin dizilerine bağlardı — R3'te tam olarak görülmemiş olması
gereken şeylere. 105 her zaman boş kolon, transdüktif bir varsayımdan
ucuz.

**Frekans, sayım değil.** Alan uzunluğu aileler arasında sistematik
farklı; ham sayımlar her kolona uzunluğu, dolayısıyla aileyi gömerdi.
Uzunluk değişmezliği test edildi.

**M0 ayarlanmadı.** Erken durdurma ve hiperparametre araması, M0'ın
skorlandığı doğrulama kümesini okumak zorunda kalırdı. Taban çizgileri
de aynı sebepten ayarsız, yani karşılaştırma eşit koşullarda.
Parametreler config'de gerekçesiyle sabit. **M0 M1'i geçerse adil bir
rövanş ikisini de ayarlamayı gerektirir** — bu şimdiden yazıldı ki
sonradan kolaycılık gibi görünmesin.

### Sonuçlar (doğrulama, tohumlar arası ortalama)

| Rejim | M0 RMSE | Pearson | en iyi taban (B1) | eşleşmiş fark | M0'ın kazandığı tohum |
| --- | --- | --- | --- | --- | --- |
| R1 | **0,849** | 0,755 | 1,166 | **−0,316** | 5/5 |
| R2 | **1,031** | 0,606 | 1,218 | **−0,187** | 5/5 |
| R3 | 1,331 | 0,183 | 1,309 | **+0,022** | **1/5** |
| R4* (aile içi) | 0,793–0,845 | 0,753–0,793 | 1,144–1,181 | **−0,324…−0,374** | 5/5 |

### Küçük bir farkı okumak: eşleşmiş karşılaştırma

R3'te M0 ile tabanın farkı 0,022, ama tohumlar arası yayılım ±0,064.
İki ortalamayı karşılaştırmak bu yayılımı taşıyor ve fark gürültü gibi
görünüyor. Oysa yayılımın kaynağı **hangi hedef kümelerinin dışarıda
bırakıldığı** — yani tohumun kendisi, modelin değil. Aynı tohumda
çıkarma yapıldığında (M0ᵢ − B1ᵢ, sonra ortalama) bu düşüyor ve geriye
tekrarlanabilir bir sonuç kalıyor: **M0 beş tohumun yalnızca birinde
kazanıyor.** Kayıp küçük ama gürültü değil. Rapora bu kolon eklendi.

Karşılaştırıcı olarak B1 seçildi, B1–B3'ün en iyisi değil: sayıları
gördükten sonra kazanan tabanı seçmek, tabanı herhangi bir tek tabanın
gerçekten olduğundan düşük gösterir. (Pratikte fark etmiyor — B1 on üç
rejimin on üçünde de en iyi taban.)

### Asıl bulgu: R3 kaybı sıralamadan değil, seviyeden

RMSE ayrıştırması (kâhin düzeltmeleriyle; ikisi de değerlendirme
kümesinin kendi istatistiklerini kullanıyor, yani teşhis, model değil):

| R3 | ham | ortalaması kaydırılmış | doğrusal kalibre | kayma | eğim |
| --- | --- | --- | --- | --- | --- |
| B1 (sabit) | 1,309 | 1,303 | 1,303 | −0,063 | — |
| B2 (yalnız ligand) | 1,317 | 1,314 | 1,281 | +0,013 | 0,458 |
| B3 (yalnız protein) | 1,583 | 1,544 | **1,300** | +0,278 | **0,050** |
| **M0** | 1,331 | **1,285** | **1,272** | **+0,328** | 0,654 |

**M0 görülmemiş hedeflerin bağlanma gücünü sistematik olarak 0,33 log
birim eksik tahmin ediyor.** Yalnızca ortalaması düzeltildiğinde 1,285'e
iniyor ve B1'in 1,303'ünü geçiyor; doğrusal kalibrasyonla 1,272, dört
modelin en iyisi. Eğim 0,654 — tahminler aynı zamanda fazla sıkışık.
**Ham RMSE kaybının tamamı bu kaymadan geliyor, sıralamadan değil.**

Bu, B3'ün çöküşünden **nitel olarak farklı** bir başarısızlık. B3'ün
kâhin eğimi 0,050: en iyi doğrusal düzeltme bile B3'ün tahminlerini
neredeyse düz bir çizgiye indiriyor ve kalan hata (1,300) B1'in sabit
tahmininden (1,303) ayırt edilemiyor. B3'te kurtarılacak bir şey yok;
M0'da var. Bu, K59'un Pearson 0,026 gözleminden daha güçlü bir ifade:
kâhin yardımıyla bile B3'ten bir şey çıkmıyor.

**Ürün açısından önemi:** çıktı sıralı bir liste. Seviyeyi kaçırmak
atlatılabilir (kalibrasyon katmanının işi), sıralamayı kaçırmak
atlatılamaz. Yani M0 ham RMSE'de sabit tahminin gerisinde olmasına
rağmen bir geri getirme (retrieval) aracı olarak işe yarar olabilir —
ve B3 olamaz. **Uyarı:** kayma kâhinden geliyor, bir çözüm değil;
kurulabilir bir model bu sayıyı bilmez. Söylediği şey, sorunun ele
alınabilir bir alan kayması olduğu.

### Bulunup düzeltilen iki kod hatası

**1. Kısmi koşu sonuç tablosunu yok ediyordu.** Hem `07_baselines.py`
hem `08_m0.py` düz bir `to_parquet` ile bitiyordu, yani
`--regimes R3` ile koşmak dokunulmayan 60 satırı siliyordu — ve kısmi
koşu, bir ölçüm sonradan eklendiğinde yapılacak şeyin tam olarak
kendisi. `dti.runs.merge_runs` kimlik anahtarları üzerinden birleştiriyor:
yeni satırlar eşleşenleri değiştiriyor, geri kalanı kalıyor, yalnızca
bir tarafta olan kolonlar NaN ile hayatta kalıyor. Altı test, en
önemlisi dokunulmayan rejimlerin hayatta kaldığı.

**2. Sabit tahmin ediciye uydurma bir kalibrasyon eğimi atanıyordu.**
`rmse_variants`, doğrusal uydurmayı `np.std(y_pred) > 0` ile koruyordu.
Ama **43.148 birebir aynı float64 değerin `np.std`'si 0 değil,
1,8e-15** — çıkardığı ortalama yuvarlanmış bir toplam. R3'te B1'in her
tahmini aynı genel ortalama (hedeflerin %100'ü görülmemiş, hepsi geri
düşüyor), yani `polyfit` saf yuvarlama gürültüsüne doğru uydurdu ve
tezin tablosuna **0,508 eğim** yazdı. `np.ptp` hiçbir şey çıkarmadığı
için aynı değerlerde tam olarak sıfır veriyor; koruma ona çevrildi,
üstüne göreli bir taban eklendi. Hatayı yeniden üreten bir test
eklendi (43.148 elemanlı sabit dizi, `assert np.std(y_pred) > 0`
satırıyla birlikte — tuzağın kendisi testte duruyor).

### Tasarım değişikliği: teşhis her zaman hesaplanıyor, raporda süzülüyor

RMSE varyantları eskiden rejim adına göre açılıyordu
(`regime.startswith("R4")`). Yanlış koşul: ayrıştırmanın bir şey
söylemesi için **değerlendirme kümesinde eğitimde görülmemiş hedef
olması** gerekiyor. R4'ün doğrulama kümesi bilinçli olarak eğitim
ailelerinden geliyor, yani oradaki varyantlar kayma ~0 ve eğim ~1,15
ölçüyordu: raporda 30 satır gürültü. Buna karşılık R3 — teşhisin asıl
gerekli olduğu yer — kapalıydı.

Varyantlar bir `polyfit` kadar pahalı, o yüzden artık **her zaman
hesaplanıp saklanıyorlar**, ve neyin raporlanacağına rapor zamanında
karar veriliyor: `regimes_with_unseen_targets`, B1'in zaten kaydettiği
`b1_fallback_share > 0` üzerinden okuyor. Böylece bir sunum kararı asla
yeniden eğitime mal olmuyor — ki olsaydı bu teşhis 90 dakikaya
bakıyordu. Aynı süzgeç, aile dışı test kümesi açıldığında R4 satırlarını
kendiliğinden geçirecek.

### M1 için ne demek

M1'in sınavı R3, ve **oradaki tek doğru ölçüt ham RMSE değil.** M0'ın
gösterdiği şey, ham RMSE'nin iki farklı başarısızlığı (B3'ün sıralama
yokluğu ile M0'ın seviye kayması) aynı rakamla cezalandırdığı. 12 Aralık
kapısı bu yüzden şöyle okunmalı: M1, R3'te B1'i **ayrıştırılmış**
ölçütlerde geçiyor mu, ve sıralama ölçütlerinde (Pearson/Spearman,
sonra D6'/Recall@1%) M0'ın 0,183'ünün üstüne çıkıyor mu.

**Nerede / Where:** `src/dti/classical.py`, `src/dti/runs.py`,
`tests/test_classical.py` (11 test), `tests/test_runs.py` (6 test),
`tests/test_metrics.py` (+2 test), `scripts/08_m0.py`,
`reports/tables/10_m0.md`, `data/interim/m0_runs.parquet`


---

## K61 — M1 kuruldu: 12 Aralık kapısının cevabı hayır, ve ortalamalar bunu yanlış söylüyordu

**Ne yapıldı:** M1 (donuk ChemBERTa-2 384-d + donuk ESM-2 650M 1280-d →
concat → [512, 256] MLP) 13 rejim × 5 tohum = 65 bölme üzerinde eğitildi ve
**doğrulama** kümesinde değerlendirildi. İlk koşu 19 dakika; R4'ün 50 bölmesi
aşağıdaki protokol hatası yüzünden 35 dakikada yeniden koştu. Test kümesi
açılmadı.

### Sonuçlar (doğrulama, tohumlar arası ortalama)

| Rejim | M1 | M0 | B1 | eşleşmiş M1−M0 | M1'in kazandığı |
| --- | --- | --- | --- | --- | --- |
| R1 (hedef görülmüş) | **0,833** | 0,849 | 1,166 | **−0,016** | **5/5** |
| R2 (bileşik görülmemiş) | 1,079 | **1,031** | 1,218 | +0,048 | 0/5 |
| R3 (hedef görülmemiş) | 1,461 | 1,331 | **1,309** | +0,130 | 1/5 |
| R4* (doğrulama aile içi) | 0,804–0,875 | 0,793–0,845 | 1,144–1,181 | +0,011…+0,041 | 0–3/5 |

### Kapının cevabı: hayır

Kapının sorusu *M1, B1–B3'ü ve M0'ı geçiyor mu?* idi ve K60 nereye
bakılacağını daraltmıştı: R3, doğrulama kümesinde eğitimde görülmemiş hedef
bulunan **tek** rejim, yani transfer hakkında doğrulamadan bir iddia
kurulabilecek tek yer. **Orada M1 hiçbir ölçütte geçmiyor.**

### Asıl metodolojik bulgu: ortalamalar ile eşleşmiş karşılaştırma çelişiyor

Tohumlar arası ortalamalara bakılırsa M1, R3'te sıralama ölçütlerinin
hepsinde önde: Pearson 0,223 vs 0,183, Spearman 0,204 vs 0,169, CI 0,568 vs
0,557. **Bu okuma yanlış.** Tohum tohum:

| R3 ölçüt | eşleşmiş M1−M0 | M1'in daha iyi olduğu tohum |
| --- | --- | --- |
| Pearson | +0,040 | 3/5 |
| Spearman | +0,035 | **1/5** |
| CI | +0,011 | **1/5** |
| kalibre RMSE | −0,003 | 3/5 |

Pearson ortalamasındaki farkın **tamamı tek bir tohumdan** geliyor: tohum
1'de M0'ın Pearson'ı **−0,016**'ya çöküyor (M1'in 0,254). O tohum dışında M1
dörtte üçünde geride; Spearman ve CI'da beşte dörtte geride. Doğru ifade:
**M1, R3'te M0'dan daha iyi sıralamıyor.**

M1'in gerçek farkı **kararlılık**: R3 Pearson'ı tohumlar arasında 0,14–0,26,
M0'ın −0,02 ile 0,31 arasında. Daha iyi değil, hangi hedef kümelerinin
dışarıda kaldığına daha az bağımlı.

Bu, K60'ta eklenen eşleşmiş karşılaştırmanın ikinci kez kazandığı yer. İlkinde
küçük bir farkın gürültü olmadığını gösterdi; burada görünür bir üstünlüğün
var olmadığını gösterdi. İki yönde de çalışıyor, ve bu rapora **tam olarak bu
şekilde** yazıldı — ortalamalar tablosu tek başına yanlış sonuca götürüyordu.

### Kayma, temsil kalitesiyle birlikte büyüyor

R3'teki kâhin kaymaları: B1 −0,06 → B2 +0,01 → B3 +0,28 → M0 +0,33 →
**M1 +0,48**. Model eğitim hedefleri hakkında ne kadar çok şey öğrenirse,
görülmemiş bir hedefi bildiğine doğru o kadar güçlü çekiyor. M1'in eğimi de
0,396 — tahminler hem yarım log birim aşağı kaymış hem de gereğinden fazla
yayılmış: kendinden emin biçimde yanlış. Kalibre edildiğinde 1,269, M0'ın
1,272'siyle ayırt edilemez (eşleşmiş fark −0,003).

### Üç tasarım kararı

**1. Boyut bazında standardizasyon, yalnızca eğitim satırlarından.** İki kol
farklı ölçekte geliyor (molekül |v| medyanı 9,67, protein 5,32; boyut bazında
std medyanı 0,188 vs 0,057) ve protein kolunun bir boyutunun std'si kendi
medyanının **27 katı** (1,56) — standardize edilmeden o tek boyut protein
yarısını domine ederdi. İstatistikler **eğitim satırlarından** alınıyor, tablo
tamamından değil: dışarıda bırakılmış bir hedefin vektörü modelin girdi
ölçeğine karışırsa bu kaçaktır, ve R3'te tam olarak rejimin saklamak için var
olduğu şey hakkında kaçaktır.

Hesap, tablonun kendi satırları üzerinde **ağırlıklı iki geçişle** yapılıyor,
toplanmış kopya üzerinde değil: 200.000 protein satırını 1.280 float64 kolonda
toplamak 2 GB geçici bellek isterdi, oysa toplandığı tablonun 565 satırı var.
`E[x²]−E[x]²` kısayolu kullanılmadı — bir boyutun yayılımı ortalamasının
yanında küçük olduğunda iki neredeyse eşit sayıyı çıkarıyor, ki bu boyutlar
tam olarak öyle görünüyor. Doğrudan karşılaştırmalı test var.

**2. Erken durdurma doğrulama kümesinde değil, eğitimden oyulmuş gruplu bir
iç kümede.** Config `early_stopping_patience: 10` diyordu, ama doğrulama
kümesinde durmak modeli onu seçen veriyle puanlamak ve B1–B3 ile M0'ın hiç
sahip olmadığı bir avantaj vermek olurdu. Eğitim satırlarının %10'u, **grup
bütün olarak** ayrılıyor.

Gruplama asıl nokta: R3'te rastgele bir iç bölme eğitimle aynı hedefleri
içerirdi, yani model hedefleri ezberlerken de iyileşmeye devam eder ve erken
durdurma **en çok ezberleyen modeli seçerdi** — ölçülen başarısızlığın tam
kendisi.

**3. Hiçbir şey ayarlanmadı.** Genişlikler, dropout, öğrenme oranı, yığın
boyutu ve sabır config'de koşudan önce sabitlendi. Havuzlama `mean`, çünkü
config önceden öyle diyordu; `cls` diskte duruyor ve kullanılmadı — yani M1,
M0'ın sahip olmadığı bir model-seçim avantajı almadı.

**Kalan asimetri, adıyla yazıldı:** M1 nerede duracağını bir iç kümede
seçiyor, M0'ın 600 ağacı sabitti. İç küme skorlama kümesi değil, yani kaçak
değil — ama M0'ın sahip olmadığı bir serbestlik derecesi. M1 kıl payı
kazanırsa eşlenmiş rövanş, M0'a aynı iç bölmede erken durdurma vermektir.
(Kazanmadı, yani rövanş şimdilik gerekmiyor.)

### Bir protokol hatası, raporun kendi öz-denetimiyle yakalandı

Rapora bir kolon eklendi: **`iç−doğ`** = iç durdurma kümesinin RMSE'si eksi
doğrulama kümesinin RMSE'si. Sıfıra yakın olması gerekir; iç bölme, skorlanan
katmanın dağılımını yansıtmalı.

İlk koşuda bu kolon R4'te **+0,20 … +0,37**, diğer her yerde ~0 çıktı. Sebebi:
R4'ün iç durdurma kümesini **hedef kümelerine göre** ayırmıştım, gerekçe
olarak da "R4'ün dış bölmesi bir aileyi dışarıda bırakıyor, eşleşen iç bölme
ikinci bir aileyi de bırakmak zorunda kalırdı" diye yazmıştım. Bu gerekçe
alakasızdı: `split_r4a`, R4'ün **doğrulama** katmanını eğitim ailelerinden
`rng.permutation(remaining)` ile kuruyor — rastgele satırlar, tam olarak R1
gibi. Yani iç bölmenin de rastgele olması gerekiyordu.

Sonucu: M1 görülmemiş hedeflerde seçilip görülen hedeflerde puanlanıyordu.
100 çağdan **5–11'inde** duruyordu ve R4 RMSE'leri 1,02–1,08 çıkıyordu.
`R4: "random"` düzeltmesinden sonra `iç−doğ` R4'te de ~0 (−0,003…+0,004),
çağlar 48–92'ye çıktı ve RMSE'ler **0,18–0,24 düzeldi** — M1 ile M0 arasındaki
tüm farktan büyük bir düzeltme.

**Hata sonuçlar görüldükten sonra bulundu ve bu açıkça kaydediliyor.**
E3/K31 disiplini bir eşiğin veriye bakıldıktan sonra seçilmesini yasaklıyor;
bu o değil, çünkü düzeltmenin yönünü bölme kurulum kodu belirliyor, hangi
ayarın daha iyi puan verdiği değil. Yine de iddianın denetlenebilir kalması
için ilk koşu silinmedi:
`data/interim/m1_runs_superseded_r4_target_inner.parquet`. R1, R2 ve R3 bu
hatadan etkilenmedi, yani kapının cevabı değişmiyor — düzelen tek şey, R4
satırlarının artık gerçek bir karşılaştırma olması.

### Çağ bütçesi bağlayıcı: bazı satırlar alt sınır

R1'de beş tohumun beşi, R4'ün üç ailesinde bir kısmı 100 çağ bütçesine dayandı
ve iç RMSE hâlâ iyileşiyordu. Bütçe önceden sabitlendiği için büyütülmedi, ama
rapora ⚠ işareti eklendi: sabır tükendiği için duran bir koşu yakınsamıştır,
bütçe dolduğu için duran koşunun RMSE'si **ulaşabileceğinin alt sınırıdır**.
İkisi aynı sayıyı yazdığı için işaret olmadan ayırt edilemezdi. M1'in R1 ve
R4 sayıları bu yüzden olduğundan kötü olabilir — ki bu, M1 lehine bir
belirsizlik ve öyle raporlandı.

### Ürün için ne demek

v2 tasarımının yedek planı devreye giriyor: ürünün vaadi bir transfer iddiası
değil, **kanıt paneli + geri getirme aracı** olarak yazılmalı. M1'in R3'te
M0'ı sıralamada da geçmediği göz önüne alındığında, modelin görülmemiş
hedeflere dair bir iddiası yok.

Son söz 8. aşamada: buradaki sıralama ölçütleri (Pearson/Spearman/CI) ürünün
gerçek ölçütü değil. Ürün sıralı bir liste veriyor, yani ölçüt D6′ geri
getirme protokolü ve Recall@1% (K52). Bu tablo o testi ikame etmiyor; yalnızca
iyimser olmak için bir sebep bırakmıyor.

### Yan iş: üç script'te kopyalanmış kod tek yere taşındı

Bölme keşfi (`discover_splits`), gömme tablosu yükleme (`load_tables`),
eşleşmiş karşılaştırma hücresi (`paired_rmse_cell`) ve kalibrasyon bölümü üç
script'te kopyalanmaya başlamıştı. `dti.runs` ve `dti.embeddings`'e taşındı —
özellikle gömme indeks eşlemesi için önemli, çünkü o eşleme yanlış olsa her
tahmin başka bir molekülün vektörünü kullanır ve hiçbir şey çökmez.

**Nerede / Where:** `src/dti/fusion.py`, `tests/test_fusion.py` (20 test),
`scripts/09_m1.py`, `reports/tables/11_m1.md`,
`data/interim/m1_runs.parquet`,
`data/interim/m1_runs_superseded_r4_target_inner.parquet`


---

## K62 — Teşhisler: iki model de görülen hedefi okuyor, görülmemişte M1 yalnız *aileyi* okuyor

**Ne yapıldı:** D3 (aile içi karıştırma), onun ölçeği olan küresel protein
ikamesi, tasarımın zorunlu **duman testi** (molekül ikamesi) ve D5 (hedef ön
yanlılığı), M0 ve M1 üzerinde **R1 ve R3**'te, beş tohumda. 19 dakika.

**Yalnız R1 ve R3, ve bu kasıtlı.** R1'de bütün hedefler eğitimde görülmüş ve
yalnız protein tabanı hedef ortalamasına denk çıkmıştı (K59), yani aile düzeyi
ya da ön yanlılık kısayolu buraya saklanırdı. R3'te hedefler görülmemiş. R2
molekül eksenini, R4'ün doğrulaması aile içini değiştiriyor — aynı maliyeti
tekrar eder, hiçbirini cevaplamazlar.

### Yeniden fit zorunluluğu

`08_m0.py` ve `09_m1.py` ağırlık kaydetmiyor, yani teşhis script'i modelleri
yeniden fit ediyor. Bu yüzden `build_design_matrix` ve `fit_for_split`
kütüphaneye taşındı: iki ayrı orkestrasyon kopyası zamanla kayar ve kayma,
**hiç puanlanmamış bir model hakkında teşhis** olarak görünür — teşhis
olmamasından kötü, çünkü aynı derecede inandırıcı görünür.

Script yeniden fit'in kaydedilmiş RMSE'yi yeniden üretmesini şart koşuyor
(tolerans 1e-4) ve üretmezse duruyor. Yirmi yeniden fit'in yirmisinde fark
**0,00e+00**.

### İkame kuralları (ikisi de sonucun anlamı için gerekli)

**İkame asla aslını döndürmüyor.** Her satırın varlığı, havuzunda `offset`
kadar ileri duran varlıkla değiştiriliyor; `offset` 1..n−1 arasından düzgün
çekiliyor. Reddetme örneklemesi bunu yalnız beklenen değerde sağlar.

**Havuz, değerlendirme katmanının içinde kalıyor.** R3'te değerlendirme
katmanında eğitimde görülmemiş 87 hedef var, diğer 478'i eğitimde görülmüş.
Yerine 565'in içinden çekilse bazen **ezberlenmiş** bir hedef konurdu ve hata
model proteinin değiştiğini fark ettiği için değil, öğrendiği bir profili
kendinden emin biçimde tahmin ettiği için yükselirdi. İki protein ikamesi de
aynı evrenden çekiyor ve yalnız genişlikleriyle farklılaşıyor.

Ailesinde tek başına olan hedeflerin satırları **düşürülüyor**, ikamesiz
bırakılmıyor: ikamesiz bırakmak ölçülen etkiyi sıfıra doğru seyreltirdi, yani
modeli aklayan yöne.

### Sonuçlar — D3 ve duman testi (RMSE artışı)

| Model | Rejim | protein, aile içi | protein, küresel | molekül, küresel |
| --- | --- | --- | --- | --- |
| M0 | R1 | +0,424 ± 0,004 | +0,450 ± 0,005 | +0,440 ± 0,003 |
| M0 | R3 | **+0,008 ± 0,017** | **+0,014 ± 0,018** | +0,058 ± 0,048 |
| M1 | R1 | +0,532 ± 0,009 | +0,580 ± 0,016 | +0,557 ± 0,010 |
| M1 | R3 | **+0,031 ± 0,047** | **+0,125 ± 0,093** | +0,115 ± 0,049 |

**1. Görülen hedefte iki model de *hangi* proteini okuyor.** R1'de aile içi
ikame, küresel ikamenin %94'ü (M0) ve %92'si (M1) kadarına mal oluyor.
Öğrenilen şey aile imzası değil, hedefe özgü bilgi. **D3 geçiyor.**

Bu, K59'un olası bir yanlış okumasını düzeltiyor: R1'de B3 ≈ B1 çıkması
"protein temsili işe yaramıyor" demek değil — 565 farklı girdi üzerine kurulan
bir ridge'in geri kurabileceği şey hedef ortalamasından ibaret. Tam model
proteini gerçekten okuyor.

**2. Görülmemiş hedefte M0'ın protein kolu ölü.** Aile içi +0,008, küresel
+0,014; ikisi de tohum yayılımının içinde. Görülmemiş bir hedefi başka
herhangi bir görülmemiş hedefle değiştirmek M0'ın tahminini değiştirmiyor:
orada **yalnız molekül modeli**.

**3. M1 aile çözünürlüğünü koruyor, hedef çözünürlüğünü değil.** R3'te aile
içi +0,031, küresel +0,125 — dört kat fark. **ESM-2 gömmesi görülmemiş bir
hedefe aile kimliğini taşıyor, hedef kimliğini taşımıyor.** Tasarım
belgesinin D3 için yazdığı cümlenin birebir karşılığı.

Bu, K61'deki iki sayıyı birden açıklıyor: M1'in R3 Pearson'ı 0,223 ise o
korelasyon **aile düzeyinde**, ve kâhin kayması +0,48 ise model görülmemiş
hedefi kendi ailesinin ortalama seviyesine koyuyor. Bir geri getirme aracı
için bunun anlamı, "doğru aileyi öneriyor" — "doğru hedefi" değil.

### Sonuçlar — D5 (hedef ön yanlılığı)

`hedefler arası pay`: varyansın ne kadarı hedefler *arasında* (hedef içinde
değil). Tahminlerin hedef sınıf-içi korelasyonu; 1,0 demek tahminin yalnızca
hedefin fonksiyonu olduğu. Mutlak sayı tek başına bir şey söylemiyor çünkü bu
yapının bir kısmı gerçek — o yüzden aynı hesap gerçek değerler üzerinde de
yapılıyor.

| Model | Rejim | tahmin | gerçek | oran | hedef içi SS (tahmin) | (gerçek) |
| --- | --- | --- | --- | --- | --- | --- |
| M0 | R1 | 0,405 | 0,179 | 2,26 | 0,637 | 1,157 |
| M0 | R3 | 0,300 | 0,225 | 1,33 | 0,297 | 1,144 |
| M1 | R1 | 0,332 | 0,179 | 1,86 | 0,750 | 1,157 |
| M1 | R3 | **0,516** | 0,225 | **2,29** | 0,506 | 1,144 |

pChEMBL varyansının yalnız %18'i (R1) / %23'ü (R3) hedefler arasında; geri
kalanı hedef içinde, yani **hangi molekül** olduğunda. İki model de hedefi
fazla ağırlıklandırıyor ve en kötüsü M1, R3'te: tahmin varyansının yarısından
fazlası hedef kimliğiyle açıklanıyor, gerçekte dörtte birinden azı öyleyken;
hedef içi yayılım 0,506'ya sıkışıyor, gerçek 1,144.

D3 ile birlikte tek cümle: **M1 görülmemiş bir hedefe ailesinin seviyesini
atıyor ve o hedef içinde molekülden moleküle neredeyse değişmiyor.**

### Duman testi geçiyor, ama görülmemiş hedefte kıl payı

Molekülü değiştirmek R1'de +0,440 (M0) ve +0,557 (M1) — yüksek sesle geçiyor.
R3'te yalnız +0,058 ve +0,115: görülmemiş bir hedefte modelin çıktısı hangi
molekül olduğuna da neredeyse bağlı değil. **Yorum sınırı (K52):** ölçümün
yokluğu bağlanmamanın kanıtı değil, o yüzden bu bir duman testi — özgüllüğü
kanıtlayamaz, yalnız yüksek sesle başarısız olabilir. Başarısız olmuyor ama o
eşiğe yaklaşıyor.

### Ek (K63'ten sonra): RT'de çöküş yok

Teşhisler zamansal bölmede de koşturuldu:

| Model | Rejim | aile içi | küresel | molekül | aile içi / küresel |
| --- | --- | --- | --- | --- | --- |
| M0 | RT | +0,178 | +0,189 | +0,205 | **%94** |
| M1 | RT | +0,170 | +0,222 | +0,212 | **%77** |

Zamansal kaymanın altında iki model de *hangi* proteini okumaya devam ediyor.
**M1'in hedef çözünürlüğü üç rejimde: R1 %92 → RT %77 → R3 %25.** Hedefler
görülmedikçe model aile düzeyine çekiliyor, ve R3'teki çöküş genel bir
dağılım kayması belirtisi değil — özellikle görülmemiş proteine ait. Bu,
K63'ün kalibrasyon sayılarının (RT kaymaları −0,04/−0,05, R3 +0,33/+0,48)
bağımsız bir doğrulaması: iki farklı ölçüm, aynı ayrım.

D5'te RT ilginç bir yön gösteriyor: iki model de hedefe R1'den **daha fazla**
yükleniyor (oran 2,63 ve 2,55; R1'de 2,26 ve 1,86). Zamansal kayma altında
modeller her hedef hakkında bildiklerine çekiliyor — ama molekülü okumayı
sürdürüyorlar, yani bu R3'teki çöküş değil, temkinlilik.

### Bir yan hata: gruplama haritasının üçüncü kopyası

RT teşhisleri ilk denemede on dakika fit ettikten sonra `KeyError: 'temporal'`
ile düştü. `09_m1.py`'ye RT için eklenen "temporal" gruplaması
`10_diagnostics.py`'nin kendi kopyasında yoktu. Bu, bu projede kopyalanmış
orkestrasyonun **üçüncü** kayması (ilki K61'de R4'ün iç bölmesi, ikincisi
gömme indeks eşlemesi), o yüzden yamanmadı: `INNER_MODES`, `grouping_for` ve
`row_groups` `dti.fusion`'a taşındı ve **config'in adlandırdığı her
gruplamanın bir `inner_split` modu olduğunu doğrulayan bir test** eklendi —
hatayı on dakika fit etmeden yakalayacak olan şey.

Refaktörün eski sayıları değiştirmediği doğrulandı: `inner_split`'te
`groups is None` kontrolü mod kontrollerinden sonra geldiği için "grouped" ve
"random" modları groups=None ile aynı rastgele dala düşüyor, yani R1 ve R4
aynı. Teşhislerin yeniden-fit denetimi bunu ampirik olarak da doğruladı
(otuzun otuzunda fark 0,00e+00).

**Nerede / Where:** `src/dti/diagnostics.py`, `tests/test_diagnostics.py`
(18 test), `scripts/10_diagnostics.py`, `reports/tables/12_diagnostics.md`,
`data/interim/diagnostic_runs.parquet`


---

## K63 — RT kuruldu: test penceresi boş çıktı, doğrulaması sağlam, ve M1 yalnız rastgele bölmede kazanıyor

**Ne yapıldı:** RT (zamansal bölme) tekilleştirme **öncesi** aktivite
kayıtlarından kuruldu, K42'nin çift düzeyi sızıntı kontrolüyle; B1–B3, M0 ve
M1 ile puanlandı.

**Neden tekilleştirme öncesi.** Standardizasyon bir çiftin tekrarlı
ölçümlerinin medyanını alıyor, yani `dataset.parquet`'in bir satırının tarihi
yok. Tarih, ham aktivite kaydının bağlı olduğu dokümanda. RT bu yüzden
`activities.parquet` + ChEMBL `docs` tablosundan kurulup tekilleştirilmiş
satırlara geri eşleniyor.

**Kesim yılı 2021, bu veri kümesinde hiçbir sayı hesaplanmadan önce
sabitlendi** ve sonradan değiştirilmedi. Gerekçe alt kümemizin değil sürümün
bir özelliğinden alındı: ChEMBL 37'nin `docs.year` alanı 1974–2025, yani 2021
kesimi dört yıllık bir test penceresi bırakıyor; tek yıllık bir pencere sonucu
o yılın yayın karmasına bağlardı.

### Sızıntı kontrolü ve sayıları

Kural "kesimden sonraki kayıtlarla test et" değil, **"ilk kamuya açık
raporlaması kesimden sonra olan çiftlerle test et"**. 2019'da raporlanıp
2023'te yeniden ölçülen bir çift modelin bulacağı yeni bir etkileşim değil,
zaten gördüğü bir değerin yeni tarihli hâli.

| | Çift |
| --- | --- |
| Toplam | 283.353 |
| Test (ilk raporlama > 2021) | **8** |
| Sızıntı kontrolünün testten çıkardığı | **12.878** |
| Kullanılabilir yılı olmayan (eğitime) | 4.765 |

12.878 çift, kesimden sonra ölçümü olan ama ilk raporlaması önce olan
çiftler. Bu sayı fold sayılarından türetilemediği için ayrıca hesaplanıyor:
kontrolün kapattığı açığın büyüklüğü bu.

### Test penceresi boş — ve sebebi kesim değil

Test kümesinde **8 çift** var. Önceden yazılan kural bu durumda ne yapılacağını
söylüyordu: *bulgu "RT güçsüz" olur ve öyle raporlanır; sayı iyi görünene
kadar kesimi oynatmak E3/K31'in tam olarak yasakladığı manevra.* Kesim
değiştirilmedi.

Veri kümesinin çiftleri 2021'de bitiyor (2021: 2.804 çift, 2022: 1, 2023: 7).
Sebep **bağlanma alanı gereksinimi**: ChEMBL 37'nin
`predicted_binding_domains` tablosu en yeni kayıtlar için yeniden üretilmiyor.
En yüksek `activity_id`'si 22.994.980, oysa `activities` 29.331.268'e kadar
gidiyor; sınırın ötesindeki 5.590.583 kaydın **%67,6**'sı 2021 ya da sonrası
ve hiçbirinin alan eşlemesi yok.

**En az 209.020 kayıt** (2022: 82.486 · 2023: 60.766 · 2024: 46.537 ·
2025: 19.231) bu projenin diğer **bütün** süzgeçlerini geçiyor — insan tek
protein, pChEMBL var, güven skoru ≥ 9 — ve yalnızca alan gereksinimi yüzünden
düşüyor. "En az", çünkü sınırın altındaki kayıtların da bir kısmı alansız.

Yani K15'te ölçümle kapatılan bağlanma alanı temsili, yan etki olarak veri
kümesini **zamanda kesiyor**. Bu, o kararı yanlış yapmıyor; kararın
ölçülmemiş bir maliyeti olduğunu gösteriyor.

### Doğrulama katmanı sağlam, ve RT ölçülebilir

Eğitim 1976–2016, doğrulama 2017–2021, **51.813 satır** — gerçek bir beş
yıllık zamansal tutma kümesi, aynı çift düzeyi sızıntı kontrolüyle: foldlar
çiftin *ilk* raporlama yılına göre atandığı için 2010'da raporlanıp 2019'da
yeniden ölçülen bir çift eğitimde kalıyor, doğrulamaya sızamıyor. Eksik olan
RT'nin **kilit açıldığı gün** verebileceği son sayı, RT'nin kendisi değil.

### RT'nin iç bölmesi: üçüncü bir zamansal kesim

RT'nin doğrulaması eğitim döneminin en yeni yılları, yani iç erken-durdurma
kümesinin de **fit döneminin en yeni yılları** olması gerekiyor: fit < stop <
val < test. "Rastgele" bırakmak K61'de R4'te bulunan hatanın aynısı olurdu —
modeli eğittiği dönemde seçip gelecek bir dönemde puanlamak. `inner_split`'e
`mode="trailing"` eklendi (tohumdan bağımsız, çünkü en yeni yılları almakta
rastgelelik yok). Raporun öz-denetimi doğruluyor: `iç−doğ` = **−0,023**.

### Sonuçlar (doğrulama, 51.813 satır)

| Model | RMSE | Pearson | kalibre RMSE | kayma | eğim |
| --- | --- | --- | --- | --- | --- |
| B1 (sabit/hedef ortalaması) | 1,258 | 0,231 | — | — | — |
| B2 (yalnız ligand) | 1,242 | 0,251 | — | — | — |
| B3 (yalnız protein) | 1,242 | 0,239 | — | — | — |
| **M0** | **1,101** | **0,487** | 1,099 | −0,039 | 0,922 |
| M1 | 1,179 | 0,405 | 1,150 | −0,053 | 0,672 |

Eşleşmiş M1−M0: **+0,078, M1 beş tohumun sıfırında kazanıyor.**

**Zamansal kayma, görülmemiş hedefin yaptığı şeyi yapmıyor.** R3'te kâhin
kaymaları M0 +0,33 ve M1 +0,48 idi; RT'de **−0,04 ve −0,05**, eğimler 0,92 ve
0,67. İki model de zamanda iyi kalibre. Yani K60–K62'de görülen seviye
çöküşü genel bir dağılım kayması belirtisi değil, **özellikle görülmemiş
proteine** ait bir başarısızlık.

**Zorluk sırası:** RT'nin tabanı (B1 1,258) R1 (1,166) ile R3 (1,309)
arasında. Zamansal genelleme rastgeleden zor, görülmemiş hedeften kolay.

### Beş rejimin birleşik cevabı

| Rejim | Ne ölçüyor | Kazanan | Tohum |
| --- | --- | --- | --- |
| R1 | hiçbir şey (rastgele) | **M1** | 5/5 |
| R2 | görülmemiş bileşik | M0 | 5/5 |
| R3 | görülmemiş hedef | M0 | 4/5 |
| R4 | (doğrulaması aile içi) | M0 | 4–5/5 |
| **RT** | **zamansal, dağıtıma en yakın** | **M0** | **5/5** |

**Donuk dil modeli hattının M0'a üstünlüğü yalnız rastgele bölmede var — yani
hiçbir şey ölçmeyen tek bölmede.** Dağılımın kaydığı her yerde ECFP4 +
k-mer + gradyan artırma önde. Bu, projenin başlangıç motivasyonunun kendi
verisinde doğrulanması: rastgele bölme performansı olduğundan iyi gösteriyor,
ve bu sefer gösterdiği şey *hangi modelin daha iyi olduğu* konusunda da
yanıltıyor.

### Ürün için ne demek

Tasarım belgesi RT'yi birincil bölme yapıyor ve ürünün ilan edilen isabet
oranının buradan çıkacağını yazıyor. Doğrulama üzerinden bir RT sayısı
verilebilir (M0 1,101, Pearson 0,487 — projenin en iyi zamansal sayısı), ama
**kilitli test kümesinden çıkacak sayı mevcut temsille üretilemez.** İlan
edilen oran doğrulama üzerinden kurulursa, o sayının bir kez açılan test
kümesinden değil model seçimine açık bir katmandan geldiği yazılmak zorunda.

Üç yol, seçim kullanıcıya ait:

| Yol | Ne demek | Maliyet |
| --- | --- | --- |
| (a) RT'yi doğrulamada bırak | Zamansal sayı var ama kilitli testten gelmiyor; bu sayının yanında yazılır | Sıfır |
| **(b) Alan sınırlarını UniProt/InterPro'dan al** | Bağlanma alanı temsili korunur, yeni kayıtlar geri gelir | 2. aşamadan yeniden koşmak; `human_targets.fasta` zaten diskte |
| (c) Tam diziye dön | K15'i geri almak | Temsil kararını tersine çevirmek |

**(b) en çekicisi:** kaybedilen şey ChEMBL'in alan *tablosunun* güncelliği,
alan temsilinin kendisi değil.

**Nerede / Where:** `src/dti/temporal.py`, `tests/test_temporal.py` (13 test),
`src/dti/fusion.py` (`mode="trailing"`), `scripts/11_rt_split.py`,
`reports/tables/13_rt_split.md`, `data/splits/RT_seed0..4.parquet`,
`data/interim/rt_summary.parquet`, `data/interim/rt_row_years.npy`,
`data/interim/rt_domain_diagnosis.json`


---

## K64 — D6′ kuruldu: iki model de rastgeleyi 5–6 kat geçiyor, ve M1 ilk kez rastgele olmayan bir eksende öne çıkıyor

**Ne yapıldı:** D6′ geri getirme protokolü kuruldu ve B1, M0, M1 ile beş
tohumda puanlandı. Çıkarılan her (ilaç, hedef) pozitifi için ilaç, veri
kümesindeki kendi diğer bilinen hedefleri dışındaki her hedefe karşı
skorlanıyor; tohum başına **705 pozitif**, ortanca havuz **553 hedef**.

### Protokolün tamamı koşudan önce sabitlendi

Metrik havuzun ne olduğu kadar anlam taşıdığı için havuz tanımı, eşitlik
kuralı, kova eşikleri ve raporlama tabanı config'e **ilk sayı hesaplanmadan**
yazıldı ve sonradan değiştirilmedi.

**Eşitlikler ortalama sırayı alıyor.** Bu bir ayrıntı değil: her hedefe aynı
sayıyı veren bir model her şeyi eşitler ve ortalama sıra tam olarak rastgele
beklentiye `(N+1)/2`'ye düşer. Eşitlikte en iyi sırayı almak sabit tahmin
ediciye 1. sırayı ve kusursuz bir Recall@%1 verirdi — K59 bu veride sabit
tahmin edicinin geçilmesinin zor olduğunu ölçtüğü için kaçınılması gereken
tam olarak buydu. Test sabit skorlayıcının rastgele beklentiye düşmesini şart
koşuyor.

**Yenilik kovalarında bir tuzak vardı ve kapatıldı.** D6′'da her ilaç eğitimde
en az bir hedefini koruyor, yani her ilaç bir eğitim molekülü — "eğitime en
yüksek Tanimoto" kendisini bulup 1,0 döner ve bütün kovalar "tanıdık"
okunurdu, stratifikasyon tamamen boşa giderdi. `max_similarity`'ye sorgu
başına bir referansı maskeleyen `exclude` parametresi eklendi.

**"Zenginleşme" denmiyor (K52).** Veride gerçek inaktif yok: ölçülmemiş bir
çift negatif değil, bilinmiyor.

### Sonuçlar (tohum ortalaması ± ss, 705 sorgu/tohum)

| Model | Recall@%1 | MRR | NDCG@20 | ortanca sıra |
| --- | --- | --- | --- | --- |
| rastgele (hesaplanmış) | 0,011 | 0,013 | 0,013 | 277 |
| B1 (hedef ortalaması) | 0,001 ± 0,001 | 0,008 | 0,003 | 214 |
| **M0** | **0,071 ± 0,007** | **0,052** | **0,064** | **165** |
| M1 | 0,059 ± 0,010 | 0,044 | 0,054 | 165 |

M0 rastgelenin **6,5 katı**, M1 **5,4 katı**. Eşleşmiş M0−M1: Recall@%1'de M0
**5/5**, NDCG@20'de **5/5**, MRR'de 4/5 tohumda önde. Beş rejimin RMSE
tablosuyla aynı yön.

**Sıralama ekseni RMSE ekseninden farklı bir şey söylüyor.** K63'te M1 yalnız
rastgele bölmede kazanıyordu; burada iki model de rastgele beklentiyi ve
tabanı açık arayla geçiyor. Yani "M1 kaybediyor" cümlesi regresyon ölçeği
hakkındaydı, geri getirme yeteneği hakkında değil.

### B1'in başarısızlığı öğretici

B1'in ortanca sırası 214, rastgelenin 277'sinden **iyi** — hedef ortalaması
tamamen bilgisiz değil. Ama Recall@%1'i rastgelenin **0,05 katı** ve MRR'si
**0,63 katı**: listenin ortasında bilgili, **tepesinde rastgeleden kötü**.
Sebep mekanik: ilaçtan bağımsız tek bir sıralama her sorguda aynı yüksek
afiniteli hedefleri tepeye koyar ve çıkarılan pozitif tam olarak onlar değil.
Bir hipotez aracı için önemli olan tek yer tepe olduğundan bu taban ürün
açısından sıfır.

### Kimyasal yenilik ekseni — projedeki ilk M1 lehine bulgu

| Model | ölçüt | tanıdık (≥0,7) | ilişkili (0,4–0,7) | değişim |
| --- | --- | --- | --- | --- |
| M0 | Recall@%1 | 0,0805 | 0,0469 | **−41,8%** |
| M0 | NDCG@20 | 0,0711 | 0,0484 | **−31,9%** |
| M1 | Recall@%1 | 0,0620 | 0,0549 | −11,6% |
| M1 | MRR | 0,0442 | 0,0441 | **−0,1%** |
| M1 | NDCG@20 | 0,0545 | 0,0545 | **+0,1%** |

**M0'ın geri getirme yeteneği analog bağımlı, M1'in değil.** Yakın analogu
olan ilaçlardan yalnız ilişkili olanlara geçildiğinde M0'ın NDCG'si %32
düşüyor, M1'in MRR ve NDCG'si **neredeyse hiç değişmiyor**. Tohum başına
eşleşmiş oranlar da bunu veriyor: M0'ın ilişkili/tanıdık NDCG oranları
0,527–0,919 (hepsi 1'in altında), M1'in 0,694–1,359 (ortalama 1,04).

İlişkili kovada M1 eşleşmiş olarak MRR'de **5/5** ve NDCG@20'de **5/5**
tohumda önde; tanıdık kovada **0/5**. Üstünlük kovaya özgü.

**Bu K61'in tersi, ve sebebi önemli.** K61'de M1'in görünen R3 üstünlüğü tek
bir tohumdan geliyordu ve eşleşmiş karşılaştırma onu yok etti. Burada yön
tohumlar arasında oybirliğinde. Donuk dil modeli kolunun tasarım gerekçesi
projede **ilk kez** rastgele olmayan bir eksende destek buluyor.

### Üç çekince, bulguyla birlikte yazılmak zorunda

1. **M1 yükselerek değil, M0 düşerek yetişiyor.** M1 ilişkili kovada 0,0545,
   tanıdık kovadaki 0,0545 ile aynı; düşen M0. Toplamda M0 hâlâ önde
   (0,071 vs 0,059).
2. **Etki küçük ve tohumlar bağımsız değil.** İlişkili kovada tohum başına
   ~175 sorgu var; beş tohumun 3.525 çekimi **2.001 farklı çifte** düşüyor
   (ortalama 1,76× tekrar; 945 çift tek tohumda, 10 çift beşinde). "5/5
   tohum" bu yüzden beş bağımsız örneklem değil.
3. **Asıl sınav yapılamadı.** Kimyasal olarak yeni kovada (<0,4) tohum başına
   yalnız **11** pozitif var — K51'in 50 tabanının altında, o yüzden skor
   verilmiyor, yalnız sayı bildiriliyor. Ekstrapolasyon iddiasının en çok
   önemli olduğu yer tam burası ve veri onu ölçmeye yetmiyor. Faz 4 ilaçları
   bu veri kümesinde yakın analoglarla çevrili: 705 pozitifin 519'u tanıdık,
   175'i ilişkili, 11'i yeni.

### Ürün için dürüst okuma

Ortanca çıkarılan pozitif **165. sırada**, ortanca havuz 553 hedef — listenin
ilk üçte birinde, **tepesinde değil**. Recall@%1 ≈ 0,071 demek, ilk ~6 aday
gösterildiğinde doğru hedefin yakalanma oranı **yüzde yedi civarı**.
Rastgelenin altı katı ve taban sıfırken anlamlı bir sayı, ama çoğu ilaç için
doğru cevap tepede değil. İlan edilen oran bu cümleyle birlikte verilmek
zorunda. **Ve bu bir geri bulma oranı, keşif oranı değil.**

### Yalnız zamandan bağımsız kip

K50 sırayı sabitliyor: önce RT uygunluğu, sonra pozitif seçimi. K63 RT-uygun
çift sayısını 8 bulduğu için D6′-RT'nin pozitifi yok. Tasarım belgesinin
kendi tablosunda kalan kip **"örneklem büyük, iddia zayıf"** olarak yazılı ve
öyle raporlandı. Etiket endikasyonu alt kümesi de raporlanmadı: hastalık
anotasyonu (Open Targets, K32) henüz projede yok — atlanmadı, yok diye
yazıldı.

### Koşu sırasında bulunan performans hatası

`assemble_rows` her çağrıda 190.339 × 2048'lik yoğun parmak izi dizisini
baştan seyrekleştiriyordu: **çağrı başına 3,16 s**. Diğer script'ler onu
bölme başına bir kez çağırdığı için bu görünmezdi; D6′ sorgu başına
çağırıyor, yani 705 × 5 × 3,16 s = **185 dakika** — koşunun geri kalanının
tamamından fazlası. Seyrekleştirme döngü dışına taşındı (`assemble_rows`
artık hazır CSR'ı da kabul ediyor): çağrı başına **2,3 ms**, koşu ~4 saatten
**18,9 dakikaya** indi. Aritmetik birebir aynı. Aynı desen
`10_diagnostics.py`'de de kapatıldı (orada ikame başına çağrılıyordu, ~2 dk).

İkinci ders: koşu `| tail -14` ile bağlandığı için tohum başına ilerleme
satırları bir saat boyunca görünmedi — tail boru kapanana kadar hiçbir şey
yazmıyor. Uzun koşular artık log dosyasına yazıyor. Script ayrıca sonuna
kadar diske hiçbir şey yazmıyor; checkpoint'siz uzun koşu açık soru olarak
not edildi.

**Nerede / Where:** `src/dti/retrieval.py`, `tests/test_retrieval.py`
(17 test), `src/dti/similarity.py` (`exclude`), `scripts/12_d6_retrieval.py`,
`reports/tables/14_d6_retrieval.md`, `data/splits/D6_seed0..4.parquet`,
`data/interim/d6_runs.parquet`


---

## K65 — Güven katmanı kuruldu: tek bir quantile kova içinde yanılıyor, ve görülmemiş hedefte aralık uyarının kendisi

**Ne yapıldı:** Split-conformal tahmin aralıkları (sinyal 3) ve kat dışı hedef
güvenilirlik işareti (sinyal 2) kuruldu; R1, R2, R3, RT × 5 tohum × B1/M0/M1
üzerinde ölçüldü. 50,8 dakika, 20 bölme, 40 yeniden fit.

### Üretilen şey tahmin aralığı, güven aralığı değil

Güven aralığı bir parametreyi kapsar; bu, bir sonraki gözlemi kapsar. Ayrım
burada bilgiçlik değil: tek bir tahmin edilmiş afinitenin yanında "%95 güven"
okuyan bir kullanıcı bunu modelin kendinden eminliği sanır, ölçülen değerin
nereye düşeceği değil. Arayüzde ilk ad kullanılmıyor.

### Üç yerde sessiz hata yapılabilirdi

**Yarıçap sıra istatistiği, `numpy.quantile` değil.** Sonlu örneklem garantisi
sıralı mutlak artıkların `k = ceil((n+1)·0,80)`'incisini gerektiriyor. Sıra
istatistikleri arasında ara değer bulmak — olağan quantile fonksiyonunun
yaptığı şey — biraz küçük bir yarıçap verir ve garantiyi sessizce geçersiz
kılar. 1..100 artıkları için doğru cevap 81,0; `np.quantile` 80,2 diyor. Test
ikisinin farkını pinliyor.

**Örnek yetmediğinde cevap sonsuz.** n = 3 ile %80'de `k = 4 > 3`; o düzey
belgelenemiyor. Kod en büyük artığı döndürüp "yaklaşık" demiyor, sonsuz
döndürüyor ve rapor "kalibre edilemedi" yazıyor.

**Kalibrasyon bölmesi rastgele olmak zorunda — erken durdurmanın tam tersi.**
K61'de R4'ün iç bölmesinin gruplu *olmaması* hataydı. Burada gruplu *olması*
hata olurdu: split-conformal'ın garantisi kalibrasyon ve değerlendirme
noktalarının değiştirilebilir (exchangeable) olmasına dayanıyor ve onları
gruplara ayırmak garantiyi yok eden şeyin kendisi. İki bölme birbirine
benziyor, zıt şeyler istiyor; gerekçe ikisinin de kullanıldığı yere yazıldı.

**Taban veriden değil konformal sınırdan alındı.** n kalibrasyon noktasıyla
kapsama en az 0,80 ve en çok 0,80 + 1/(n+1); n = 100 aşımı yüzde birin altına
çiviliyor. Yani ölçülen kapsama bundan fazla sapıyorsa gerçek sapma.

### Havuzlanmış kapsama tutuyor — ve bu yalnız sağlamlık kontrolü

| Rejim | B1 | M0 | M1 |
| --- | --- | --- | --- |
| R1 | 0,799 | 0,799 | 0,800 |
| R2 | 0,799 | 0,797 | 0,798 |
| R3 | 0,801 | 0,801 | 0,800 |
| RT | 0,800 | 0,799 | 0,800 |

Split-conformal'ın verdiği garanti tam olarak bu, **marjinal** kapsama.
Bulgu kova içinde.

### Deneyin sonucu: tek quantile kova içinde yanılıyor

Nominal 0,80'den mutlak sapma, kovalar üzerinden:

| Rejim | global, ort. | kova başına, ort. | global, en kötü | kova başına, en kötü |
| --- | --- | --- | --- | --- |
| R1 | 0,085 | **0,015** | 0,243 | **0,096** |
| R2 | 0,027 | **0,007** | 0,093 | **0,026** |
| R3 | 0,020 | **0,005** | 0,086 | **0,015** |
| RT | 0,017 | **0,006** | 0,047 | **0,020** |

En çarpıcısı R1: global kipte kimyasal olarak yeni kovada kapsama **0,612**,
tanıdık kovada 0,808. **%80'lik olduğu söylenen bir aralık o satırların yalnız
%61'ini kapsıyor.** Kova başına kalibre edildiğinde 0,783.

Sebep mekanik: R1'de tanıdık kovada ~19.154 satır, yeni kovada ~132 satır var.
Tek quantile çoğunluğun artıklarıyla belirleniyor, azınlık kovası altında
kalıyor. Kovalar dengeliyken tek quantile bir uzlaşma oluyor, sapma küçülüyor
— ama yön hep aynı.

**Uyarı:** R1'in yeni kovası ~132 satır. Taban (100) konformal *sınırı*
denetliyor, ölçümün gürültüsünü değil; bu büyüklükte ölçülen kapsamanın
standart sapması ~0,035, yani kova başına kipte kalan sapmanın bir kısmı
gürültü.

### B1 de yanılıyor — ve bu, bulguyu güçlendiriyor

Koşudan önce B1'i bu deneyin **negatif kontrolü** sayıyordum: B1 hedef
ortalamasını veriyor, molekülü hiç okumuyor, dolayısıyla hatası kimyasal
yeniliğe bağlı olmamalı. R2 duman testi bunu destekliyor görünmüştü
(0,797 / 0,812 / 0,787). **Yanlıştı.** R1'de B1'in yeni kovadaki kapsaması
**0,611** — M0'ın 0,612'siyle aynı yerde.

Yani kimyasal olarak yeni bir satırın ölçülen değeri, kimyayı hiç kullanmayan
bir tahmin ediciden de daha uzağa düşüyor. **"Kimyasal yenilik" etiketi "model
için zor" demiyor, "bu satır zor" diyor** — kova etkisi modelin kusuru değil,
verinin özelliği. Ürün için sonucu: kova başına kalibrasyon modelin kalitesi ne
olursa olsun gerekli; iyi bir model bile tek quantille sunulursa yeni kimyada
verdiği sözü tutmaz.

### Aralık genişliği: modelin ne kattığı, ve nerede hiçbir şey katmadığı

| Rejim | B1 | M0 | M1 |
| --- | --- | --- | --- |
| R1 | 3,03 | **2,13** | 2,07 |
| R2 | 3,16 | **2,62** | 2,74 |
| R3 | 3,46 | 3,46 | 3,79 |
| RT | 3,27 | **2,84** | 3,05 |

**R3 satırı, K60–K62'nin bulgusunu ürün diline çeviriyor.** Görülmemiş
hedefte M0'ın aralığı 3,46 birim, B1'in 3,46 — **fark yok**. M1'in 3,79, yani
hedef ortalamasından **daha geniş**. Model aralığı daraltamıyor, M1
genişletiyor. Kullanıcı ±1,73 log birimlik bir aralık görüyor ve dürüst
okunuşu "bilmiyoruz". **Ayrı bir uyarı yazmak gerekmiyor: sinyalin kendisi
uyarı.**

Literatür çıpası %80 düzeyinde ~1,65 birim (Svensson ve ark.). Bütün
genişlikler çıpanın üstünde, en iyi durumda ~1,3 katı. Çıpa hedef değil,
bağlam: bu ölçekte geniş aralıklar normal ve ürünün dili buna göre kurulmak
zorunda — **sıralama aracı, nokta tahmin aracı değil.**

100 kalibrasyon tabanı bu veride hiç devreye girmedi; her kova tabanı geçti.
Kural duruyor — D6′'nın yeni kovası (11 pozitif, K64) aynı tür tabanın
gerçekten devreye girdiği yer.

### Sinyal 2: iki sınır, ikisi de raporlanmak zorunda

| Model | hedef | geçiyor | gri | değerlendirme yetersiz | kesin |
| --- | --- | --- | --- | --- | --- |
| M0 | 565 | 267 | 3 | 295 | 238 |
| M1 | 565 | 267 | 3 | 295 | 221 |

**Değerlendirilemeyen hedef payı %52.** 565 hedefin 295'inde kat dışı tahmin
sayısı 30 tabanının altında; hedef başına ortanca kat dışı tahmin 28, yani
taban tam dağılımın ortasına düşüyor. Beş tohumun doğrulama katmanları
birleştirilse pay düşerdi, ama o zaman işaret tek bir fit edilmiş modeli değil
beş modelin karışımını tarif ederdi — tohum başına hesap bilinçli tercih.

**İşaret, en çok gerektiği yerde hesaplanamıyor.** R1'de, hedeflerin eğitimde
görüldüğü rejimde, model değerlendirilebilir hedeflerin %99'unda hedef
ortalamasını geçiyor; işaret pratikte hep yeşil (yalnız 3 gri hedef). Modelin
gerçekten başarısız olduğu yer görülmemiş hedefler (K60–K62) — ama görülmemiş
bir hedefin tanımı gereği kat dışı geçmişi yok, yani işaret orada
üretilemiyor. **Boşluk sinyal 3'le kapanıyor:** R3'te aralık B1 kadar geniş
kalıyor ve uyarıyı o veriyor. İki sinyalin iki ayrı durumu karşılaması, tek
bir "güvenilirlik rozeti"ne toplanmamalarının teknik gerekçesi.

### Kapsam ve sınırlar

**K35 uygulandı:** basit sürüm (kova başına split-conformal). dAD kalibrasyon
çiftlerini bileşik–hedef komşuluğundan alıyor; **atıf verildi, uygulanmadı** ve
"yerel kalibrasyon uygulanmadı" sınırlılıklara yazıldı.

**İki belirsizlik kaynağı birleştirilmedi:** tohum yayılımı model varyansını,
konformal aralık tahmin hatasının dağılımını ölçüyor.

**R3'ün kapsaması olduğundan iyimser.** Kalibrasyon bölmesi doğrulama katmanı
içinde rastgele olmak zorunda, ama R3'ün doğrulaması görülmemiş hedeflerden
oluştuğu için iki yarı aynı hedefleri paylaşıyor: yarıçap, üzerinde ölçüldüğü
hedeflerin artıklarından geliyor. Gerçekten yeni bir hedef için aralık daha
geniş olmak zorunda. Hedefler arası ayrılmış kalibrasyon ise
değiştirilebilirliği bozardı — bu bir uygulama eksiği değil, protokolün sınırı.

**Bütün sayılar doğrulama katmanında**, kilitli test kümesinden değil.

**4. sinyal (kanıt paneli) kapsam dışı:** arayüz bileşeni, 9. aşamaya ait.

### Koşu sırasında düzeltilen kendi hatam

Script'in docstring'ine şunu yazmıştım: "R1 ve R3'te çiftler bölünüyor ama
bileşikler bölünmüyor, yani neredeyse her satır tanıdık çıkıyor." Ölçülen
tanıdık paylar: R1 0,90 · R2 0,22–0,27 · **R3 0,15–0,26** · RT 0,21. R3 hedefe
göre bölündüğü için "bileşikler eğitimde kalır" diye çıkarmıştım; oysa yalnız
tutulan hedeflere karşı ölçülmüş bir bileşik eğitimde **hiç** görünmüyor. Kova
deneyinin dişi R2, R3 ve RT'de var; tanıdıkla dolu olan tek rejim R1. Düz yazı
artık tablodan üretiliyor (`familiar_share_section`), elle iddia edilmiyor —
D6′'da da (K64) aynı dersin aynı çözümü.

Ayrıca config'de `evaluation.retrieval` hâlâ `enrichment_top1pct` ve
`ndcg_k: [10, 50, 100]` diyordu; K52 o adı yasaklamış, D6′ Recall@%1 + NDCG@20
ölçmüştü. Config hem karar kaydıyla hem kodla çelişiyordu, düzeltildi.

**Nerede / Where:** `src/dti/conformal.py`, `tests/test_conformal.py`
(27 test), `scripts/13_confidence.py`, `reports/tables/15_confidence.md`,
`config.yaml: confidence`, `data/interim/confidence_runs.parquet`,
`data/interim/target_reliability.parquet`


## K66 — RT doğrulamada kalıyor: alan sınırları ChEMBL 37'den okunmaya devam ediyor

**Karar:** K63'ün üç yolundan **(a)**. RT'nin zamansal sonucu doğrulama
katmanında kalır, kilitli testten bir zamansal sayı üretilmez, D6′-RT kipi
düşmüş sayılır ve üçü de tezde sınırlılık olarak yazılır. Bağlanma alanı
sınırları UniProt/InterPro'dan yeniden türetilmez.

### Neden (b) değil

İlk önerim (b) idi. Değişen şey veri değil, kararın değeri. (b) yolunun
satın aldığı şey RT'nin kilitli testten bir sayı üretmesi ve D6′-RT'nin geri
gelmesi; bedeli 2. aşamadan yeniden koşmak. 12 Aralık kapısı **cevaplandı**
(K61: hayır), yani RT'nin test sayısı artık hiçbir kararı değiştirmiyor —
bir tabloya satır ekliyor. Buna karşılık 9. aşamanın ölçülmüş iş yükü 16–18
çalışma günü ve jüri tarihi henüz belli değil. Yeniden koşunun kendisi
ucuz olsa bile, arkasından gelen her tablonun, her raporun ve güven
katmanının yeniden üretilmesi gerekir.

**Kaybedilen şeyin ne olmadığı önemli.** K63 bunu zaten ölçmüştü: eksik olan
ChEMBL'in alan *tablosunun* güncelliği, alan temsilinin kendisi değil. En az
209.020 kayıt diğer bütün süzgeçleri geçip yalnızca alan gereksinimi yüzünden
düşüyor, çünkü `predicted_binding_domains` en yeni kayıtlar için
üretilmiyor. Yani K15'in temsil kararı (ölçümle alınmıştı) ayakta; düşen şey
o temsilin en yeni kayıtlara uygulanabilirliği.

**Tezde nasıl yazılır.** RT'nin doğrulaması sağlam ve raporlanabilir: 51.813
satır, 1976–2016 → 2017–2021, M0 1,101. Eksik olan tek şey aynı kesimin
kilitli test katmanında tekrarlanması. Bu, "zamansal genelleme ölçülmedi"
değil, "zamansal genelleme doğrulama katmanında ölçüldü, kilitli testte
ölçülemedi ve sebebi bir kaynak veri sınırı" olarak yazılır. Sebep
raporlanabilir olduğu için sınırlılık savunulabilir.

**Gelecek iş olarak kalıyor:** alan sınırlarını UniProt/InterPro'dan türetmek
(yol b). `human_targets.fasta` diskte, yani işin girdisi hazır; yapılmayan
şey hesap değil, karar.

**Nerede / Where:** bu kayıt; `reports/tables/13_rt_split.md` (doğrulama
sayıları), K15 (temsil kararı), K50 (D6′-RT sırası), K63 (üç yol)


---

## K67 — Ürünün vaadi tek cümleye sabitlendi: geri getirme ve önceliklendirme, keşif değil

**Karar:** Ürünün vaadi şudur ve tezde, arayüzde, posterde bu biçimde geçer:

> **Kanıt destekli ilaç–hedef ilişkisi geri getirme ve hipotez
> önceliklendirme aracı.**

"İlaç yeniden konumlandırma hipotezi üreteci" ifadesi kullanılmaz.

### Bu yeni bir plan değil, yazılı yedek planın adlandırılması

Tasarım belgesi bu durumu önceden yazmıştı (`00_proje_tasarimi_v2_urun.md`,
"4. sinyalin stratejik değeri"): modelin zayıf çıkması halinde "geriye bir
erişim/arama aracı kalır, kullanıcı modele güvenmek zorunda kalmadan en
yakın ölçülmüş analogları görür." K61 o durumu ölçtü. Dolayısıyla K67 yeni
bir yön değil, yazılı yedeğin devreye alınması.

**Bir dürüstlük notu:** yukarıdaki cümlenin kendisi tasarım belgesinde
*yazılı değil*. Orada yazılı olan "erişim/arama aracı". Yani devreye alınan
şey yazılı plandır, cümle ise bu kararda ilk kez kuruluyor. Tezde "bu kararı
sonradan vermedim, baştan yazılıydı" denecekse, yazılı olanın bu olduğu
doğru aktarılmak zorunda.

### Vaadin arkasındaki ölçüm

Yedek plan bir geri çekilme değil, çünkü arkasında sayı var (K64): D6′'da
Recall@%1'de M0 rastgele beklentinin **6,5 katı**, M1 **5,4 katı**;
NDCG@20'de 4,9× ve 4,1×. Sıralama ekseninde ürün iş yapıyor. Geri çekilme
olan şey transfer iddiasıydı ve o iddia K61'de ölçülerek bırakıldı.

### Vaadin sınırı da aynı cümlede

İddia **geri bulma**, keşif değil. Sınırlar sayfasındaki cümle birebir
korunur: *"Bir ilacın bilinen hedefini geri bulmak, o ilacın yeni bir
hastalıkta işe yarayacağını göstermez."* Bu cümle tasarım belgesinde, tezin
girişinde ve arayüzde aynı biçimde geçer.

**Nerede / Where:** bu kayıt; `00_proje_tasarimi_v2_urun.md` ("4. sinyalin
stratejik değeri"), K61 (kapının cevabı), K64 (geri getirme sayıları), K52
("zenginleşme" yasağı)


---

## K68 — R4'ün test katmanı için iç durdurma kümesi: aile dışı, ve M0 aynı kümede yeniden fit edilir

**Karar, kilitli test açılmadan önce yazıldı.** R4'ün **test** katmanı
puanlanırken M1'in erken durdurma kümesi **aile düzeyinde** gruplanır:
eğitim ailelerinden biri bütünüyle durdurma kümesine ayrılır. Aynı fit
kümesi üzerinde **M0 da yeniden fit edilir**, yani iki model aynı veriyi
görür.

| Parametre | Değer |
| --- | --- |
| Gruplama anahtarı | `family` (satır düzeyinde aile etiketi) |
| Mod | `inner_split(mode="grouped")`, `groups = family` |
| Kat sayısı | **1** iç bölme (k-katlı değil) |
| Durdurma ailesinin seçimi | `default_rng(seed)` ile eğitim ailelerinden biri |
| Tohum | bölmenin tohumu, 0–4 |
| M0 | aynı fit kümesinde yeniden fit, 600 ağaç sabit |

### Neden `random` değil

Config'in kuralı şu: **iç bölme, puanlanan katmanın nasıl kurulduğunu
yansıtır.** R4'ün *doğrulama* katmanı `split_r4a` içinde
`rng.permutation(remaining)` ile, yani eğitim ailelerinden rastgele
satırlarla kuruluyor — bu yüzden doğrulama için `random` doğru ve K61'de
`target`'tan `random`'a çevrilmesi bir düzeltmeydi, tercih değil. R4'ün
*test* katmanı ise **aile dışı**. Aynı kural, aynı yerden okunduğunda, test
için `grouped` diyor. Kural değişmiyor; kuralın uygulandığı katman
değişiyor.

`random` bırakılsa, durdurma noktası görülmüş ailelerden seçilip puan
görülmemiş ailede verilirdi: K61'in R4'te yakaladığı hatanın tam aynısı, bu
kez ters yönde ve kilitli testte, yani bir kez.

### Neden M0 da yeniden fit ediliyor

`fusion.py` bu gerilimi zaten adıyla yazmıştı: aile dışı bir durdurma kümesi
M1'i üç aileyle eğitilmiş bırakır, M0 ve taban çizgileri dörtle. Bu, M1'i
temsille ilgisiz bir sebeple geride gösterir — ve bu proje tam bu tür
asimetrileri ölçmek için kuruldu. Çözüm durdurma kümesinden vazgeçmek değil,
**M0'ı aynı fit kümesinde yeniden fit etmek**: o zaman handikap ortak olur ve
karşılaştırma eşleşmiş kalır. Bedeli ucuz, M0 bölme başına ~1,7 dakika; 5
aile × 5 tohum = 25 ek fit, ~42 dakika.

**Sonucu: R4 testinde M0'ın iki sayısı olur** — dört aileyle (doğrulama
koşullarıyla kıyaslanabilir olan) ve üç aileyle (M1 ile eşleşmiş olan).
İkisi de raporlanır; **eşleşmiş karşılaştırma üç aileli olandır.** Tek bir
sayı seçip diğerini saklamak, bu projenin eşleşmiş karşılaştırma
disiplininin tersi olurdu.

### Kabul edilen sapma

`inner_val_fraction: 0.1` bu kipte tutmuyor: bir aile eğitim satırlarının
kabaca dörtte biri, yani durdurma kümesi hedeflenen %10 değil ~%25 olur.
Sapma gizlenmiyor, kuralın sonucu olarak kaydediliyor — grup büyüklükleri
çok eşitsiz olduğunda `inner_split`'in kesri zaten yaklaşık ve bir grubu iki
yakaya bölmek yapılmayacak tek şey.

### Değerlendirilip bırakılan üç seçenek

1. **Aile dışı durdurma, M0 dörtte kalır.** Mirror doğru, karşılaştırma
   eşleşmemiş. Bırakıldı: M1'i veri miktarıyla cezalandırır.
2. **Eğitim aileleri içinde hedef kümesiyle gruplama.** Handikap yok, ama
   puanlanan katmanın sorduğu soruyu sormuyor — model o ailenin diğer
   üyelerini görmüş oluyor.
3. **Erken durdurmayı tamamen bırakıp sabit çağ bütçesi.** M0'ın sabit 600
   ağacını birebir yansıtır ve asimetriyi bitirir; ama M1'in test
   yapılandırması doğrulama yapılandırmasından ayrılır, yani M1 için
   doğrulama↔test kıyası bozulur. Bırakıldı, ama **eşlenmiş rövanşın** doğal
   biçimi bu.

### Uygulama notu (14 Aralık 2026, test açılmadan önce)

Tablodaki mod satırı uygulamada **`grouped` değil `one_group`** oldu, ve
bu kararın kendisini korumak için. `grouped`, `inner_val_fraction`'a ulaşana
kadar grup almaya devam ediyor; eğitim ailelerinden biri %10'un altındaysa
(nükleer reseptörler öyle) ve ilk o çekilirse, ikinci bir aile de durdurma
kümesine giriyor — M1 bazı tohumlarda iki, bazılarında üç aileyle eğitilmiş
olurdu. Kararın yazdığı şey "eğitim ailelerinden **biri**"; `one_group`
tam olarak bir aileyi `default_rng(seed)` ile seçiyor ve kesri yok sayıyor.
`tests/test_inner.py` `grouped`'ın bu hatayı gerçekten yaptığını da
gösteriyor.

Eşleşmiş M0 `m0_runs.parquet`'e `model = "M0_matched"` olarak yazılıyor;
dört aileli satır `"M0"` olarak kalıyor. İki satırın fit kümesi aynı
fonksiyondan (`inner.stopping_split`) geliyor, M1'inki de; test bunu dizi
eşitliğiyle sabitliyor.

**Nerede / Where:** bu kayıt; `config.yaml:
models.m1_frozen_lm.head.inner_grouping_test` ve
`models.m0_classical.matched_refit`, `src/dti/inner.py`
(`inner_split(mode="one_group")`, `inner_grouping_for`, `stopping_split`),
`scripts/08_m0.py`, `scripts/09_m1.py`, `src/dti/splits.py::split_r4a`,
`tests/test_inner.py`, K61 (R4 iç bölme hatası)


---

## K69 — Servis modeli M0; M1'in kova üstünlüğü bulgu ve gelecek-iş anahtarı olarak kalıyor

**Karar:** Arayüzün sıralamasını **M0** (ECFP4 + LightGBM) üretir. M1'in
artefaktları kaydedilir ve tezde kullanılır, ama servis etmez. Yanıt, hangi
modelin ve hangi sürümün skoru verdiğini açıkça döndürür.

### Gerekçe

**Genel sıralamada M0 önde ve eşleşmiş olarak öyle.** D6′'da Recall@%1 M0
0,071 ± 0,007, M1 0,059 ± 0,010; M0 **5/5 tohumda** önde. Beş rejimin RMSE
tablosuyla aynı yön.

**M1'in ilişkili kovadaki üstünlüğü gerçek, ama raporun kendisi yanına üç
uyarı yazmış** (K64): M1 yükselerek değil M0 düşerek yakalıyor; etki küçük;
tohumlar bağımsız değil (3.525 çekiliş → 2.001 ayrı çift, 1,76× tekrar).
Ürünün motorunu, kendi raporunun üç uyarıyla işaretlediği bir etkiye
dayandırmak bu projenin ölçüm disiplininin tersi olur. Bulgu tezde durur,
motorda durmaz.

**Bir de mühendislik tarafı var ve küçümsenmemeli.** M0 servis edilince
artefakt tek bir `joblib` dosyası olur; çıkarımda **torch ve transformers
gerekmez.** M1 servis edilse, veri kümesinde olmayan bir SMILES için
ChemBERTa-2'nin çıkarım zamanında koşması gerekir — `embeddings.load_encoder`
bunu yapabiliyor, yani imkânsız değil, ama Docker imajına torch +
transformers + sabitlenmiş kontrol noktası girer. Tek komutla açılması
istenen bir demo için bu gerçek bir maliyet.

### Kararı geri açacak şey

M1 bir noktada **eşleşmiş** olarak öne geçerse (K68'in 3. seçeneği ya da
M0'a erken durdurma veren eşlenmiş rövanş), servis modeli kararı yeniden
açılır. Karar modele duyulan bir tercihe değil ölçüme bağlı, ve ölçüm
değişirse karar da değişir.

**Nerede / Where:** bu kayıt; K64 (D6′ sonuçları ve üç uyarı), K61 (rejim
rejim sıralama), `src/dti/classical.py::fit_gbm`,
`src/dti/embeddings.py::load_encoder`


---

## K70 — Depo teslim öncesi private, teslim sonrası public

**Karar:** Depo teslime kadar **private**, teslimden sonra yeniden
**public**. Adres ve commit geçmişi korunur, yani bağlantılar ve etiketler
(`v0-transfer-frozen`) teslim sonrası aynı yerde olur.

**Eylem kullanıcıya ait** — GitHub ayarı, kod değişikliği değil.

### Gerekçe

Teslim öncesi akademik süreçle ilgili iki risk var; ikisi de ölçülemez
türden, yani önlem ucuz olduğu için alınıyor. Gerekçenin ayrıntısı, bu
depoda değil, yerel durum raporunda tutuluyor — kararın kendisi teknik,
gerekçesi kişisel akademik sürece ait.

### Private yapmanın geri almadığı şey

Depo 18 Kasım'dan beri 9 commit'le public'ti ve 29 Kasım'da 7. ile 8.
aşamanın tamamı push edildi. Private'a almak **yayılmış olanı geri
getirmez**: fork, klon, arama motoru önbelleği ve üçüncü taraf aynalar
olabilir. Karar riski küçültüyor, sıfırlamıyor; kayda bu biçimde geçiyor ki
sonradan "kapatmıştık" diye fazla şey varsayılmasın.

**Nerede / Where:** bu kayıt; K38 (ChemBERTa-2 lisans beyanı),
`04_durum_raporu_2026-11-30.md` §8 (akademik zamanlama)


---

## K71 — Servis fit'i bütün satırlar: "yalnız train + val" kuralı uygulanamaz

**Karar.** `scripts/14_export_service_artifacts.py` servis modelini veri
setinin **tamamında** fit ediyor. Manifest `fit: "all_rows"` ve yanında bir
not taşıyor, böylece bir servis tahmini kat dışı sanılamıyor.

**9. aşama planının İP1 maddesi bunun tersini yazıyordu:** *"Servis modeli
yalnız train + val satırlarında fit edilir; `fold == test` satırları hiçbir
aşamada girdiye girmez"*, hem de sert bir assert'le. O kural **uygulanamaz**,
ve bunu kuralın kendisi değil ölçüm söylüyor. 75 bölme dosyasının tamamı
tarandığında:

| Rejim (tohum 0) | test katı |
| --- | --- |
| R1 | 42.503 |
| R2 | 42.650 |
| R3 | 68.822 |
| R4a_gpcr | 122.142 |
| R4a_kinase | 85.163 |
| R4a_protease | 39.639 |
| RT | **8** |
| D6 | 0 |

Bütün test katlarının **birleşimi 283.353 satır**, yani veri setinin
**%100'ü**; hiçbir rejimde test olmayan satır sayısı **sıfır**. 13 rejimin
her biri kendi test katını kendi çiziyor, bir satır R1'de train iken
R4a_gpcr'de test olabiliyor. "Yalnız train + val" diye bir küme yok; kural
harfiyen uygulansaydı fit sıfır satırla kalırdı.

**Hatanın kaynağı kayda geçsin:** kural plan v2'ye tek bir bölme dosyası
(R1: train 198.347 / val 42.503 / test 42.503) okunup "bölme dosyaları tek
bir `fold` sütunu taşıyor" diye genellenerek yazıldı. Genelleme yanlıştı.
9. aşamayı yazan oturum uygulanamaz kuralla karşılaşınca `all_rows`'u seçip
bunu "karar numarası bekleyen seçim" olarak işaretledi; doğru davranış buydu
ve bu karar onu onaylıyor.

### Kuralın amacı yine de korunuyor

Amaç kilitli testin tahminine sızıntı olmamasıydı. O amaç üç yerden
korunuyor, ve hiçbiri bu fit'e bağlı değil:

1. **Tezin test sayıları bu fit'ten gelmiyor.** `07_baselines.py`,
   `08_m0.py` ve `09_m1.py` kendi rejimlerinin train katında fit edip test
   katını skorluyor. Servis fit'i ayrı bir artefakt ve hiçbir tez sayısı
   üretmiyor.
2. **Sinyal 2 kat dışı olmak zorunda, ve betik bunu reddederek zorluyor.**
   `14_export_service_artifacts.py` hedef güvenilirliğini kendisi
   hesaplamıyor: `target_reliability.parquet` yoksa
   `"signal 2 has to be out of fold and cannot be computed here"` diyip
   duruyor.
3. **Aralık servis fit'inin artıklarından gelmiyor.** Yarıçap RT'nin
   ölçülmüş kalibrasyonundan okunuyor (K72). Bütün satırlarda fit edilmiş
   bir modelin kendi artıklarından yarıçap üretmek, kalibrasyonun bütün
   anlamını yok ederdi.

### Bedeli, açıkça

**Dağıtılan modelin kendi isabeti hiçbir yerde ölçülmüyor.** Tezdeki her
başarım sayısı başka bir fit'e ait; bu fit onlardan daha çok satır görüyor,
dolayısıyla "muhtemelen daha iyi" ama ölçülmemiş. Servis edilen aralığın
kapsaması da başka bir fit üzerinde ölçüldü (K72). Ürünün hiçbir ekranı bu
fit için bir başarım sayısı ilan etmiyor; ilan edilen oran RT'den okunuyor ve
model kartı her sayının hangi kümeden geldiğini yazıyor.

### Değerlendirilip bırakılanlar

- **Tek bir rejimin test katını dışlamak.** RT'ninki 8 satır, yani fiilen
  hiçbir şey dışlamaz. R1'inki 42.503 satır, ama o zaman da servis modelinin
  kendi sayısı olmuyor: R1'in test sayıları train katında fit edilmiş bir
  modeli anlatıyor, servis modeli train + val'de fit edilmiş olurdu. Bedel
  ödenir, karşılığı alınmaz.
- **Servis için yeni, ayrı bir dilim ayırmak.** Veriden kalıcı olarak kesip
  atmak gerekirdi ve çıkan sayı tezdeki hiçbir sayıyla karşılaştırılabilir
  olmazdı.
- **Ölçülmüş fit'lerden birini servis etmek** (örneğin R1 train'de fit
  edilmiş M0). O zaman ürün, verinin elverdiğinden ölçülebilir biçimde kötü
  bir model dağıtırdı; karşılığında elde edilen tek şey, zaten tezde duran
  bir sayıyı ürün sayfasına da yazabilmek olurdu.

**Nerede / Where:** bu kayıt; `scripts/14_export_service_artifacts.py`
(modül başlığı ve `main`), `src/dti/artifacts.py` (`_manifest_for`,
`load_bundle`), `docs/03_servis.md`, `config/config.yaml: service:`,
K69 (servis modeli M0), K72 (servis edilen aralık), K27 (iddia sınırı)


---

## K72 — Servis edilen aralık RT'nin kalibrasyonundan geliyor

**Karar.** `service.calibration_regime: "RT"`, `calibration_variant:
"per_bucket"`. Servis edilen güven aralığının yarıçapı RT koşusunun ölçülmüş
kova-koşullu kalibrasyonundan okunuyor; rejim, varyant ve tohum manifest'e
yazılıyor, yani servis edilen bir aralık onu üreten koşuya kadar
izlenebiliyor.

**Gerekçe.** Zamansal bölme bu projede dağıtıma en yakın ölçüm: ürün yarın
yeni ölçülecek bir çifti tahmin ediyor, RT de tam olarak bunu taklit ediyor.
Ürünün ilan edilen isabet oranı zaten RT'den okunuyor; aralığın da aynı
yerden gelmesi, ekranda yan yana duran iki sayının aynı koşuyu anlatması
demek.

**K66 ile tutarlı.** K66 RT'yi doğrulamada bıraktı, yani buradaki kalibrasyon
bir **doğrulama** ölçümü; servis edilen aralık hiçbir test sayısı ima
etmiyor. Kilitli test açıldığında RT'nin test sayısı üretilmeyecek, dolayısıyla
bu yarıçap da değişmeyecek.

**Tohum yayılımı yarıçapa katılmıyor** (`confidence:` bunu yasaklıyor):
yarıçap servis edilen modelin kendi tohumundan geliyor, öbür tohumlarınki
manifest'te bağlam olarak duruyor. Tohumlar arası yayılımı yarıçapa eklemek,
ölçülmemiş bir belirsizliği ölçülmüş gibi göstermek olurdu.

**Açık boşluk.** Yarıçap RT'nin kendi fit'i üzerinde ölçüldü; servis edilen
model bütün satırları gören başka bir fit (K71). Beklenen yön, tanıdık
kovalarda muhafazakâr olması: daha çok veri gören modelin hatası daha küçük
olmalı, yarıçap da o hatayı fazlasıyla kapsamalı. **Beklenti bir garanti
değildir** ve bu kayıt onu garanti diye sunmuyor.

**Değerlendirilip bırakılanlar.** R1'in kalibrasyonu (rastgele bölme
dağıtımı değil, en iyi hâli taklit eder); `pooled` varyantı (havuzlanmış
yarıçap, yeni kimya kovasını tam da uyarması gereken yerde saklar — K65);
yarıçapı servis fit'inin artıklarından yeniden hesaplamak (K71'in kendi
gerekçesi bunu yasaklıyor).

**Nerede / Where:** bu kayıt; `config/config.yaml: service.calibration_regime`,
`scripts/14_export_service_artifacts.py::calibration_block`,
`src/dti/artifacts.py` (`Bundle.radius_for`), `docs/03_servis.md`,
K65 (kova-koşullu kalibrasyon), K66 (RT doğrulamada), K71 (servis fit'i)


---

## K73 — joblib 1.6.0'a sabitlendi, ve paket sürümü manifest'te duruyor

**Karar.** `requirements.txt` ve `requirements-service.txt` joblib'i
**1.6.0**'a sabitliyor. Paketin manifest'i yazan joblib'in sürümünü
(`joblib_version`) taşıyor ve `load_bundle` okuyan joblib'in `major.minor`
sürümü tutmuyorsa paketi okunabilir bir hatayla reddediyor.

**Sorun.** 9. aşama her iki dosyada joblib'i `1.4.2`'ye sabitlemişti,
gerekçesi de yazılıydı: paketin model dosyası bir joblib dump'ı, yani sürüm
paket biçiminin parçası. Ama ölçüm venv'inde **1.6.0** kurulu. Paket burada
1.6.0 ile üretilip imajda 1.4.2 ile okunsaydı, hata okunabilir bir mesaj
yerine ham bir unpickle hatası olarak çıkardı — `BUNDLE_VERSION` yerleşimi
denetliyor, joblib'in dump biçimini değil.

**Yön neden yukarı.** Pin'i 1.4.2'de bırakıp venv'i düşürmek, **kilitli test
açılmadan önce ölçüm ortamını değiştirmek** olurdu. Bu projede ölçüm ortamı
test açılana kadar olduğu gibi kalıyor; o yüzden değişen taraf pin oldu, venv
değil. joblib 1.6.0 dağıtım imajına da kuruluyor, iki taraf artık aynı sürümü
yazıp okuyor.

**Neden `major.minor`, tam eşitlik değil.** Yama sürümleri dump biçimini
değiştirmiyor; 1.4 ile 1.6 arasındaki fark ise bu denetimin var olma sebebi.
Paket her zaman yeniden üretilebilir bir türev olduğu için sıkı olmanın
maliyeti düşük: reddedilen paket yeniden export edilir.

**Nerede / Where:** bu kayıt; `requirements.txt`, `requirements-service.txt`,
`src/dti/artifacts.py` (`_manifest_for`, `load_bundle`),
`tests/test_service.py`, K69 (servis modeli M0, tek joblib)


---

## K74 — Doğrulama ve test koşuları ayrı dosyalara yazılır

**Karar.** `07_baselines.py`, `08_m0.py` ve `09_m1.py` koşularını
`dti.runs.runs_file(interim, stem, fold)`'un verdiği yola yazıyor. Doğrulama
katmanı bugünkü adını koruyor (`m0_runs.parquet`), test katmanı `_test`
ekiyle ayrı bir dosyaya gidiyor (`m0_runs_test.parquet`).

**Kusur, kilitli test açılmadan önce bulundu.** Üç betik de kayıtlarına bir
`"fold"` alanı yazıyordu, ama hiçbiri onu merge anahtarına koymuyordu:

```
07_baselines.py  merge_runs(..., ("regime", "seed", "baseline"))
08_m0.py         merge_runs(..., ("regime", "seed", "model"))
09_m1.py         merge_runs(..., ("regime", "seed", "model"))
```

`merge_runs` anahtarı tutan eski satırları değiştiriyor, ve test koşusunun
üçlüsü doğrulama koşusununkiyle birebir aynı. Mevcut dosyalarda `fold`
sütunu hiç yoktu, yani ayırt edecek bir şey de yoktu. `m0_runs.parquet`'in
bir kopyası üzerinde **ölçüldü**:

```
ONCE : 70 satir, fold sutunu yok, R1 tohum 0 rmse = 0.8535
SONRA: 70 satir, hepsi fold='test', hayatta kalan dogrulama satiri = 0
```

Yani test koşusu, bir kez koştuğunda üç dosyadaki bütün doğrulama
sayılarının üstüne yazıyordu. Sıradan bir hata olsa yeniden koşulurdu;
**kilitli test bir kez açılıyor**, dolayısıyla kayıp kalıcı olurdu. Üstelik
model kartı "doğrulama satırları silinmeyecek" diye yazılı söz veriyor.

### Neden ayrı dosya, neden merge anahtarına `fold` eklemek değil

Anahtara `fold` eklemek ilk bakışta daha temiz görünüyor, ama yayılımı
büyük ve sessiz:

- `recorded_rmse` (`10_diagnostics.py:141`, `13_confidence.py:120`) satırı
  `(regime, seed)` ile seçip `.iloc[0]` alıyor. İki kat aynı dosyada olsaydı,
  sıralamada önce gelen dönerdi — ve `merge_runs` anahtara göre sıraladığı
  için bu `"test"` olurdu. Doğrulama teşhisi sessizce bir test sayısıyla
  karşılaştırma yapardı.
- `merge_runs`, anahtar sütunu eksik olan bir dosyayı reddediyor. Mevcut üç
  koşu dosyasında `fold` sütunu olmadığı için hepsinin geri doldurulması
  gerekirdi.
- `09_m1.py` raporu için `m0_runs` ve `baseline_runs`'ı da okuyor; bunların
  da kat süzmesi gerekirdi.

Ayrı dosya bunların hiçbirini gerektirmiyor: mevcut her okuyucu bugünkü
dosyayı okumaya devam ediyor. Ek bir faydası da var — **"kilitli test açıldı
mı?" sorusu artık bir sütun okunarak değil, dizine bakılarak yanıtlanıyor.**

### Bu kararın kapsamadığı

Rapor dosyaları (`reports/tables/09_baselines.md`, `10_m0.md`, `11_m1.md`)
hâlâ tek adlı; test koşusu doğrulama raporunun üstüne yazar. Bu **geri
alınabilir**, çünkü parquet'ler artık hayatta: `--test` vermeden
`--report-only` koşmak doğrulama raporunu yeniden üretiyor. Doğrulandı: 07 ve
08 için yeniden üretilen dosyalar öncekiyle **bayt bayt aynı**. Raporlardaki
yorum cümlelerinin elle düzeltilmesi gereği 9. aşama notlarındaki haliyle
duruyor.

**Nerede / Where:** bu kayıt; `src/dti/runs.py` (`runs_file`, modül başlığı),
`scripts/07_baselines.py`, `scripts/08_m0.py`, `scripts/09_m1.py`,
`tests/test_runs.py`, `docs/05_model_karti.md` (doğrulama satırları durur),
K68 (test katmanı iç bölmesi)


---

## K75 — Hastalık katmanı Open Targets'tan geliyor, ve kapsam ölçüldü

**Karar.** Zincirin son halkası kuruldu: `scripts/15_pull_disease_layer.py`
hedefleri Open Targets'a eşliyor ve hedef başına skoru en yüksek 20 ilişkiyi
`data/interim/target_diseases.parquet` dosyasına yazıyor. K32 bu katmanı
önceden kararlaştırmıştı; burada yazılan onun *uygulaması* ve ölçümü.

**Önce kapsam ölçüldü, sonra kod yazıldı.** K32'nin şartı buydu: zincir
(ChEMBL hedef → UniProt accession → Ensembl gen → Open Targets) her adımda
kayıplı ve *ölçülmeyen kayıp raporlanamaz*. Ölçüm, 14 Aralık 2026:

| Adım | Sayı | Oran |
| --- | ---: | ---: |
| Kapsamdaki hedef (benzersiz accession) | 565 | — |
| Ensembl genine eşlenen | 565 | %100,0 |
| En az bir ilişkisi olan | 565 | %100,0 |

Kayıp yok. Tasarımın *"kapsam düşük çıkarsa katman yalnız eşlenebilen
hedeflerde gösterilir"* yedek planı bu sürümde gerekmedi. Sayı yine de
yazılı duruyor, çünkü sonraki bir Open Targets sürümünde düşerse bunun
görünmesi gerekiyor.

### Eşleme doğrulanıyor, güvenilmiyor

`mapIds` bir **arama** ucu. Tanımadığı bir accession'a "bulamadım" demiyor;
en iyi tahminlerini sıralı olarak döndürüyor. Bu yüzden bir isabet ancak
Open Targets'ın kendi `uniprot_swissprot` kimliği sorulan accession'a
**eşitse** kabul ediliyor.

Bu, katmanın tek taşıyıcı kontrolü. Doğrulanmamış bir isabet başka bir genin
hastalıklarını bu hedefe asardı — ve satır kusursuz görünürdü: skor, hastalık
adı, terapötik alan, hepsi yerinde. Aşağıda hiçbir şey fark etmezdi. Negatif
iddia `tests/test_disease_layer.py`'de sabitli: sıralamada birinci gelen
yanlış gen reddediliyor, tek isabet olsa bile.

### "Hastalık" demek tam doğru değil

Ölçerken çıktı ve kaydedilmeye değer: en kalabalık terapötik alan 4.378
satırla `phenotype`. İçinde GWAS'tan gelen *saç rengi*, *alkol tüketimi* gibi
satırlar var. Bunlar Open Targets'ın kendi deyimiyle hedef–**özellik**
ilişkileri; katmanın adı "hastalık" ama kapsamı daha geniş. Arayüzde her
satırın yanında alan adı yazılı duruyor, böylece okuyan hangi tür terime
baktığını görüyor. Tez metninde de "hedef–hastalık" değil "hedef–özellik
ilişkisi" demek daha doğru.

### Tam liste saklanmıyor

Hedef başına en yüksek 20 ilişki tutuluyor. Kapsamdaki hedeflerin gerçek
ilişki sayısı ortanca **496**, en az 36, en çok **5.860** (EGFR). Hepsini
saklamak ~750 bin satır ve paket bütçesini (K74'ten sonra 61 MB) aşan bir
dosya demekti; ürün bir hedefin hastalık bağlamını gösteriyor, katalog değil.

### Skor tahminle birleştirilmiyor

Tasarımın sıralama kuralı burada da geçerli: ilişki skoru ile tahmin edilen
aktivite **çarpılmıyor ya da toplanmıyor**. İki ayrı sütun, iki ayrı sıralama.
Çekim sorgusu birleşik bir skor alanını zaten istemiyor, ve bir test bunu
sorgu metninde sabitliyor — çünkü böyle bir alan ilk olarak "sıralama için"
diye eklenirdi.

### Kapsamadığı

Open Targets sekiz kaynak için **etki yönü** değerlendirmesi sunuyor ve
tasarım bunu doğrudan arayüze koymayı planlıyordu. Bu çekim onu getirmiyor:
yön bilgisi ilişki satırında değil, kanıt (`evidences`) kayıtlarının içinde
ve hastalık başına ayrı sorgu gerektiriyor. Atlanmadı, yapılmadı — ve
tasarımın kapatılamayan satırı yerinde duruyor: *bir hedefe bağlanmak o
hedefi aktive mi inhibe mi ettiğini söylemez.*

Open Targets ilişki skorlarını her veri sürümünde yeniden hesaplıyor. Sürüm
(**26.09**), API sürümü ve çekim tarihi hem `docs/versions.md` dosyasına hem
`data/interim/open_targets_version.json` içine yazıldı; tezdeki her hastalık
sayısı bu sürüme ait.

**Nerede / Where:** bu kayıt; `scripts/15_pull_disease_layer.py`,
`config/config.yaml` (`disease_layer`), `tests/test_disease_layer.py`,
`reports/tables/16_hastalik_katmani.md`, `docs/versions.md`, K32 (katmanın
kendisi), K74 (paket bütçesi)


---

## K76 — Hastalık katmanı pakette seçime bağlı, ama manifest'te beyanlı

**Karar.** K75'in çektiği katman ürüne bağlandı: `diseases.parquet` pakete
giriyor, `GET /api/diseases` onu sunuyor, Görünüm A genişletilmiş satırda
gösteriyor. Tablo **zorunlu dosya değil**, ama paketin onu taşıyıp taşımadığı
manifest'ten okunuyor — dosya sisteminde yoklanarak değil.

**Neden seçime bağlı.** Katman, ölçüm boru hattının hiç yapmadığı bir ağ
çağrısına dayanıyor. `15_pull_disease_layer.py` koşturulmamış bir makinede
dışa aktarılan paket, eskiden sunduğu her tahmini sunmaya devam ediyor;
hastalık katmanı olmadan. Bu *olağan* bir durum, bozuk bir durum değil, ve
`REQUIRED_FILES` listesine eklemek onu bozuk saymak olurdu.

**Neden yine de manifest karar veriyor.** "Bu pakette katman var mı?" sorusunu
dosyanın varlığına bakarak cevaplamak iki sessiz hataya açık: bir yere
sürüklenmiş eski bir `diseases.parquet` sunulurdu, ya da beyan edilmiş bir
katmanın eksik dosyası boş bir panel olarak görünürdü. Bunun yerine:

- **Tablo ile künyesi birlikte yolculuk ediyor.** `save_bundle` birini
  diğeri olmadan reddediyor. Gerekçe K75'in kendisi: Open Targets ilişki
  skorlarını her veri sürümünde yeniden hesaplıyor, yani sürümü bilinmeyen
  bir skor kimsenin tekrarlayamayacağı bir sayı.
- **Beyan edilip dosyası bulunmayan katman yüklemede adıyla patlıyor** —
  "paket Open Targets 26.09 katmanı beyan ediyor ama `diseases.parquet` yok".
  Sonraki bir isteğin boş paneli değil.
- **Beyan edilmemiş tablo yok sayılıyor.**

Yerleşim değiştiği için `BUNDLE_VERSION` 2 → 3. Sürüm *taşıyabilir* demek,
*taşıyor* demek değil; hangisi olduğunu manifest'in `disease_layer` alanı
söylüyor (`null` ya da künye).

### Kendi ucu, kanıt paneli gibi

İlişkiler 50 satırlık bir profile iliştirilseydi istek başına 1.000 satır
taşınırdı. `GET /api/diseases?tid=` genişletme anında çağrılıyor ve sonuç
satırın üzerine yazılıyor, yani panel kapanıp açılınca yeniden istenmiyor —
`evidence` ile birebir aynı düzen.

**Katman yoksa 200 dönüyor, 404 değil.** Hedef var ve servis sağlıklı; eksik
olan yalnız katman. 404, istemciye yanlış hedefi sorduğunu düşündürürdü.
Yanıt `available: false` ve ne yapılacağını söyleyen bir sebep taşıyor.

### Panelin söylemek zorunda olduğu iki şey

1. **Kaç tanesini göstermediği.** Hedef başına 20 ilişki saklanıyor ama
   gerçek sayı ortanca 496, en çok 5.860. `n_total_in_open_targets` olmasa
   20 bütün hikâye gibi okunurdu.
2. **Yön uyarısı, her yanıtta.** Tasarım bu satırın katmanın göründüğü *her
   yerde* durmasını istiyor, o yüzden yanıtın bir alanı — arayüzün hatırlaması
   gereken bir şey değil.

Skor tahminle birleştirilmiyor: yanıtta birleşik bir alan yok ve bir test
`prediction`, `combined`, `overall`, `pchembl` geçen bir anahtar çıkarsa
kırılıyor. Böyle bir alan ilk olarak "sıralama için" diye eklenirdi.

**Nerede / Where:** bu kayıt; `src/dti/artifacts.py` (`DISEASES`,
`Bundle.diseases`, `has_disease_layer`), `scripts/14_export_service_artifacts.py`
(`disease_table`), `api/main.py` (`/api/diseases`, `/health`),
`web/src/app/api.types.ts`, `web/src/app/app.component.*`,
`tests/test_service.py`, `docs/07_api.md`, K75 (katmanın kendisi), K69
(servis modeli)


---

## Açık sorular / Open questions

- **Tez formatı.** Bölümün zorunlu şablonu henüz verilmedi. Geldiğinde K5
  uyarınca yalnız metin taşınacak.
- ~~**Bağlanma alanı temsili.**~~ **Kapandı (K15).** Ölçüldü, temsil
  korunuyor, geri düşme kapatıldı.
- ~~**Aktivite başına çoklu alan eşlemesi.**~~ **Kapandı (K20).** Ölçüldü:
  birden fazla alan *ailesine* eşlenen aktivite yok (0); gerçek belirsizlik
  tek alanın tekrarlı *kopyalarında* ve 18.553 aktiviteyi etkiliyor. Sayı
  düşürme tablosuna girdi.
- ~~**Temsil birimi: hedef mi aktivite mi.**~~ **Kapandı (ölçüldü).** 804
  hedefin **803'ü** bütün aktivitelerinde tek bir alana eşleniyor; tek
  istisna, aktivitelerin %0,6'sı. Yani aktivite başına eşleme ile hedef başına
  eşleme fiilen çakışıyor: PPDMs aktivite düzeyinde ek bilgi vermiyor ve
  R3/R4'ün `tid` üzerinden gruplaması temsil birimiyle tutarlı. Bölme kodunda
  ayrı bir doğrulama gerekmiyor.
- **D6′-RT kipi, RT ile birlikte düştü.** K50 sırayı sabitliyor: önce RT
  uygunluğu, sonra pozitif seçimi. RT-uygun çift sayısı 8 olduğundan
  D6′-RT'nin pozitif havuzu da boş — yani D6′ yalnız **zamandan bağımsız**
  kipte koşabilir, ki tasarım belgesinin kendi tablosunda bu "örneklem büyük,
  iddia zayıf" olarak yazılı. Güçlü kipin geri gelmesi K63'teki (b) yoluna
  bağlı. Bu, D6′ kurulmadan önce bilinmesi gereken bir sonuç.
- **Sinyal 2 görülmemiş hedefte üretilemiyor (K65).** İşaret yalnız eğitimde
  görülmüş hedeflerde hesaplanabiliyor ve orada pratikte hep yeşil; modelin
  başarısız olduğu yerde yok. Boşluğu sinyal 3 kapatıyor, ama ürün dilinde
  "görülmemiş hedef" ayrı bir durum olarak gösterilmek zorunda.
- **Hedeflerin %52'si güvenilirlik için değerlendirilemiyor (K65).** Taban 30,
  hedef başına ortanca kat dışı tahmin 28. Tohumları birleştirmek payı
  düşürür ama işareti beş modelin karışımı yapar.
- **D6′'nın yeni kovası boş (K64).** Kimyasal olarak yeni ilaçlarda geri
  getirme ölçülemedi (tohum başına 11 pozitif, K51 tabanının altında).
  Ekstrapolasyon iddiası bu veriyle sınanamaz; faz 4 evrenini genişletmek ya
  da iddiayı kovayla sınırlamak gerekiyor.
- **M1'in ilişkili kovadaki üstünlüğü doğrulanmayı bekliyor (K64).** Yön
  tohumlar arasında oybirliğinde ama etki küçük ve tohumlar bağımsız değil.
- **Eşlenmiş rövanşın biçimi (K68, K69).** K68'in 3. seçeneği — erken
  durdurmayı bırakıp iki modele de sabit bütçe vermek — asimetriyi
  bitiren en temiz kip, ama M1'in doğrulama↔test kıyasını bozuyor. M1
  eşleşmiş olarak öne geçerse hem rövanş hem servis modeli kararı (K69)
  yeniden açılır.
- **Uzun koşular checkpoint'siz.** `12_d6_retrieval.py` ve benzerleri sonuna
  kadar diske yazmıyor; yarıda kesilen koşu tamamen kayıp.
- ~~**RT'nin test penceresi (K63).**~~ **Kapandı (K66): yol (a).** RT
  doğrulamada kalıyor, kilitli testten zamansal sayı üretilmiyor,
  D6′-RT düşmüş sayılıyor; üçü de tezde sınırlılık. Alan sınırlarını
  UniProt/InterPro'dan türetmek gelecek iş.
- ~~**Ürünün vaadinin yeniden yazılması (K61).**~~ **Kapandı (K67).**
  Vaat tek cümleye sabitlendi: *kanıt destekli ilaç–hedef ilişkisi geri
  getirme ve hipotez önceliklendirme aracı*. 12 Aralık kapısının cevabı
  (hayır) ve onu izleyen daralma tezde ölçümle gerekçelendirilir.
- **Eşlenmiş rövanş (M0'a erken durdurma).** M1 nerede duracağını bir iç
  kümede seçiyor, M0'ın 600 ağacı sabit. M1 kazanmadığı için rövanş şimdilik
  gerekmiyor; M1 bir noktada öne geçerse gerekir (K61).
- **Çağ bütçesi R1 ve R4'te bağlayıcı.** 100 çağ, bu rejimlerde sabır
  tükenmeden doluyor ve M1'in sayıları alt sınır. Büyütmek M1 lehine bir
  değişiklik olacağı için bu koşuda yapılmadı; **önceden yazılmış ayrı bir
  ablasyon** olarak koşulabilir.
- **Kalibrasyon süzgecinin ekseni.** `regimes_with_unseen_targets` yalnız
  hedef eksenini görüyor; R2 tabloya %0,06'lık bir tesadüfle giriyor (doğru
  sonuç, yanlış sebep). Koşu başına iki eksende kayma payı kaydedilmesi 8.
  aşamaya bırakıldı (K61).
- ~~**R4'ün test katmanı için iç bölme.**~~ **Kapandı (K68), test
  açılmadan önce yazıldı.** Aile düzeyinde gruplu durdurma kümesi, tek
  iç bölme, durdurma ailesi tohumla seçiliyor; M0 aynı fit kümesinde
  yeniden fit ediliyor, yani M0'ın R4 testinde iki sayısı olur ve
  eşleşmiş olan üç aileli olanıdır.
- **İyon kanallarında yardımcı altbirimler.** `ion channel` ön eki, gözenek
  oluşturmayan yardımcı altbirim ailelerini de kapsıyor. K20'den sonra aile
  35 hedefe indi; hangi hedeflerin yardımcı altbirim olduğu ve çıkarılmaları
  gerekip gerekmediği bu daralmış liste üzerinde karara bağlanacak.
- **R2'nin yeniden tanımlanması.** K26 R2'de test bileşiklerinin %81,7'sinin
  eğitimde ≥0,40 komşusu olduğunu gösterdi. Seçenekler: (a) olduğu gibi bırakıp
  denetim sayısıyla birlikte raporlamak, (b) R4b'deki gibi bölme sonrası süzgeç
  eklemek, (c) kümeleme eşiğini yükseltmek. Tez açısından en bilgilendirici
  olanı muhtemelen (a) + (b)'yi ayrı bir rejim olarak sunmak: ikisinin skor
  farkı, "görülmemiş küme" ile "görülmemiş kimya" arasındaki mesafeyi doğrudan
  ölçer. Karar kullanıcıya ait.
- **İyon kanalı ailesinin inceliği.** 35 hedef / 19.545 çift ile bu aile R3
  (görülmemiş hedef) için sınırda. R4'te dışarıda bırakılan aile olarak hâlâ
  kullanılabilir, ama R3'ün aile içi kırılımında güven aralıkları geniş
  olacak; rapor edilmesi gerekir.
