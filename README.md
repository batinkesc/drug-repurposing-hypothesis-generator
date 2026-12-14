# İlaç Yeniden Konumlandırma Hipotezi Üreteci

## Drug Repurposing Hypothesis Generator

ChEMBL biyoaktivite verisi üzerine kurulu bir ilaç–hedef aktivite tahmin modeli
ve onun üzerine, tahmin edilen hedefleri hastalık ilişkileriyle birleştirip
**sıralanmış ve belirsizliği işaretli bir hipotez listesi** üreten bir araç.
Lisans bitirme projesi.

A drug–target activity model built on ChEMBL bioactivity data, and on top of it
a tool that combines predicted targets with disease associations to produce a
**ranked, uncertainty-flagged list of hypotheses**. Undergraduate final-year
project.

---

## ⚠️ Ne iddia edilmiyor / What this does NOT claim

Bu bölüm projenin en önemli kısmı ve kodda da bir karar kaydına bağlı (K27).

> **Araç hiçbir çıktıda terapötik fayda iddia etmez. Çıktı birimi, yönü
> bilinmeyen bir bağlanma hipotezidir.**

- **Terapötik fayda değil.** Bir hedefe bağlanmanın tahmin edilmesi, bir ilacın
  bir hastalıkta işe yaradığı anlamına gelmez.
- **Etki yönü değil.** Afinite "ne kadar sıkı bağlanıyor"u söyler; aktive mi
  inhibe mi ettiğini söylemez. Yön yalnız *bilinen* çiftler için, ChEMBL
  mekanizma tablosundan gösterilir.
- **Nedensellik değil.** Hedef–hastalık ilişkisi "bu hedefi vurmak hastalığı
  iyileştirir" demek değildir.
- **"Bağlanmaz" yargısı değil.** Veride gerçek inaktif kayıt yok; ölçülmemiş
  bir çift negatif değil, bilinmiyordur.
- **Yeni kullanım keşfi değil.** Bilimsel iddia **geri bulma**dır: eğitimden
  çıkarılmış, *bilinen* ilaç–hedef çiftlerinin ne kadarı aday listesinin üstüne
  taşınıyor ve bu oran kimyasal yenilik arttıkça nereye düşüyor.

Araç bir **araştırma ve eğitim amaçlı triyaj aracıdır**, klinik karar desteği
değildir.

**In English:** the tool never claims therapeutic benefit. Its output unit is a
binding hypothesis of unknown direction. The scientific claim is *retrieval* of
known drug–target pairs held out from training, not discovery of new uses. It is
a research and teaching triage tool, not clinical decision support.

---

## Durum / Status

| Aşama / Stage | Durum |
| --- | --- |
| 0 · Ortam ve veri kaynağı (ChEMBL 37, sürüm + SHA-256) | ✅ |
| 1 · ChEMBL envanteri ve aile eşlemesi | ✅ |
| 1b · Protein temsili kararı (bağlanma alanı) | ✅ |
| 2 · Veri çekme ve süzme (739.699 aktivite) | ✅ |
| 3 · Molekül standardizasyonu (368.307 benzersiz molekül) | ✅ |
| 4 · Veri seti kurulumu (**283.353 hedef–bileşik çifti**) | ✅ |
| 5 · Bölmeler ve kaçak denetimi (13 rejim × 5 tohum) | ✅ |
| 6 · Gömme çıkarımı (ChemBERTa-2 + ESM-2 650M) | ✅ |
| 7 · Taban çizgileri (B1–B3), M0, M1 | ✅ |
| 8 · Deneyler, teşhisler, geri alma protokolü | ✅ D3/D5/duman testi, RT, D6′, güven katmanı (sinyal 1–3; sinyal 4 arayüz) |
| 9 · Uygulama ve tez | 🔄 Servis, arayüz, paketleme ve kartlar yazıldı (`docs/03_servis.md`, `docs/05_model_karti.md`); hastalık katmanı, demo kaydı ve tez metni açık |

**Veri seti:** 283.353 hedef–bileşik çifti, 565 hedef, 190.339 molekül, 5
protein ailesi, pChEMBL ortanca 6,92.
**Test:** 330 test geçiyor.

### Modelleme sonuçları / Modelling results

13 rejim × 5 tohum = 65 bölme, **doğrulama** kümesinde. Test kümesi
açılmadı (`training.test_set_locked`). Tam tablolar:
[`09_baselines.md`](reports/tables/09_baselines.md),
[`10_m0.md`](reports/tables/10_m0.md),
[`11_m1.md`](reports/tables/11_m1.md), [`12_diagnostics.md`](reports/tables/12_diagnostics.md), [`13_rt_split.md`](reports/tables/13_rt_split.md), [`14_d6_retrieval.md`](reports/tables/14_d6_retrieval.md), [`15_confidence.md`](reports/tables/15_confidence.md).

| Rejim | Ne ölçüyor | B1 (sabit) | M0 | M1 | Kazanan |
| --- | --- | --- | --- | --- | --- |
| R1 | hiçbir şey (rastgele) | 1,166 | 0,849 | **0,833** | **M1**, 5/5 |
| R2 | görülmemiş bileşik | 1,218 | **1,031** | 1,079 | M0, 5/5 |
| R3 | **görülmemiş hedef** | **1,309** | 1,331 | 1,461 | kimse |
| R4 | (doğrulaması aile içi) | 1,144–1,181 | **0,793–0,845** | 0,804–0,875 | M0 |
| **RT** | **zamansal, dağıtıma en yakın** | 1,242 | **1,101** | 1,179 | M0, 5/5 |

M0 = ECFP4 + amino asit kompozisyonu + 3-mer frekansları → LightGBM.
M1 = donuk ChemBERTa-2 + donuk ESM-2 650M → sığ füzyon başlığı.
Hiçbiri ayarlanmadı. `B1` kolonu her rejimde en iyi taban çizgisi.

- **Donuk dil modeli hattının üstünlüğü yalnız rastgele bölmede var — yani
  hiçbir şey ölçmeyen tek bölmede.** M1 R1'i beş tohumun beşinde kazanıyor;
  görülmemiş bileşikte, görülmemiş hedefte ve zamansal bölmede M0 önde. Bu,
  projenin başlangıç motivasyonunun kendi verisinde doğrulanması — rastgele
  bölme yalnız performansı değil, **hangi modelin daha iyi olduğunu** da
  yanlış gösteriyor.
- **Görülmemiş bir hedefte hiçbir model, ortalamayı söylemekten iyi değil.**
  R3, doğrulama kümesinde eğitimde görülmemiş hedef bulunan tek rejim ve orada
  en iyi ham RMSE sabit tahmin eden B1'e ait. M1 ile M0 arasındaki fark da
  M1'in aleyhine (eşleşmiş, beş tohumun dördünde).
- **M1, görülmemiş bir hedefte yalnız *aileyi* okuyor.** Proteini aynı aileden
  başkasıyla değiştirmek RMSE'yi +0,031 bozuyor, rastgele bir aileyle
  değiştirmek +0,125. Görülen hedefte iki ikame de +0,53/+0,58, yani orada
  model hedefe özgü bilgi kullanıyor. ESM-2 gömmesi görülmemiş hedefe aile
  kimliğini taşıyor, hedef kimliğini taşımıyor — bir geri getirme aracı için
  bu "doğru aileyi öneriyor" demek, "doğru hedefi" demek değil.
- **Seviye çöküşü dağılım kaymasının genel belirtisi değil.** Görülmemiş
  hedefte kâhin kaymaları M0 +0,33 ve M1 +0,48; zamansal bölmede −0,04 ve
  −0,05, yani iki model de zamanda iyi kalibre. İkame testleri aynı şeyi
  bağımsız olarak söylüyor: M1'in hedef çözünürlüğü **R1 %92 → RT %77 →
  R3 %25**. Başarısızlık özellikle görülmemiş **proteine** ait.
- **Protein kolu görülen hedefi ezberliyor, görülmemişte çöküyor.** Yalnız
  protein tabanı B3, R1'de B1'e eşit (1,169 vs 1,166) ama R3'te 1,583 — sabit
  tahminin altında, Pearson 0,026. Kâhin kalibrasyonunun eğimi **0,050**: en
  iyi doğrusal düzeltme bile B3'ü düz bir çizgiye indiriyor, yani
  kurtarılacak bir sıralama yok.
- **Başarısızlığın cinsi modele göre değişiyor.** M0 ve M1 görülmemiş
  hedefleri sistematik olarak eksik tahmin ediyor (kâhin kayması M0 +0,33,
  M1 +0,48) ve kalibre edildiklerinde sabit tahmini geçiyorlar (1,272 /
  1,269 vs 1,303). B3'te düzeltilecek bir seviye hatası bile yok. Kayma,
  temsil kalitesiyle birlikte büyüyor: B1 −0,06 → B2 +0,01 → B3 +0,28 →
  M0 +0,33 → M1 +0,48.
- **Ortalamalar tek başına yanlış sonuca götürüyor.** M1, R3'ün sıralama
  ölçütlerinde ortalamada önde görünüyor (Pearson 0,223 vs 0,183), ama farkın
  tamamı M0'ın çöktüğü tek bir tohumdan geliyor; Spearman ve eşleşme
  indeksinde M1 beşte dörtte geride. Bu depodaki tüm karşılaştırmalar bu
  yüzden **tohum tohum eşleşmiş** olarak da raporlanıyor.
- **Modellerin hiçbiri ayarlanmadı.** Ayarlamak, modellerin skorlandığı
  doğrulama kümesini okumak zorunda kalırdı; parametreler config'de koşudan
  önce sabitlendi. M1'in erken durdurması eğitim satırlarından oyulmuş,
  rejimin kendi gruplamasıyla ayrılmış bir iç kümede yapılıyor.

### D6′ — geri getirme / retrieval (K64)

Ürünün kalite iddiası regresyon hatası değil, **anotasyonlu pozitiflerin geri
bulunması**. Çıkarılan her (ilaç, hedef) çifti için ilaç, kendi diğer bilinen
hedefleri dışındaki her hedefe karşı skorlanıyor; tohum başına 705 pozitif,
ortanca havuz 553 hedef. Eşitlikler **ortalama sırayı** alıyor, yani sabit bir
skorlayıcı tam olarak rastgele beklentiye düşüyor. Tam tablo:
[`14_d6_retrieval.md`](reports/tables/14_d6_retrieval.md).

| Model | Recall@%1 | MRR | NDCG@20 | ortanca sıra |
| --- | --- | --- | --- | --- |
| rastgele (hesaplanmış) | 0,011 | 0,013 | 0,013 | 277 |
| B1 (hedef ortalaması) | 0,001 | 0,008 | 0,003 | 214 |
| **M0** | **0,071 ± 0,007** | **0,052** | **0,064** | **165** |
| M1 | 0,059 ± 0,010 | 0,044 | 0,054 | 165 |

- **Sıralama ekseni, RMSE ekseninden farklı bir şey söylüyor.** İki model de
  rastgele beklentiyi 5–6 kat geçiyor (M0 6,5×, M1 5,4×). Yani "M1 yalnız
  rastgele bölmede kazanıyor" cümlesi regresyon ölçeği hakkındaydı, geri
  getirme yeteneği hakkında değil. Genelde yine M0 önde, eşleşmiş 5/5 tohumda.
- **M0'ın geri getirme yeteneği analog bağımlı, M1'in değil.** Yakın analogu
  olan ilaçlardan (≥0,7 Tanimoto) yalnız ilişkili olanlara (0,4–0,7)
  geçildiğinde M0'ın NDCG'si **%32 düşüyor**, M1'in **%0,1 değişiyor**.
  İlişkili kovada M1 eşleşmiş olarak MRR ve NDCG'de **5/5 tohumda** önde;
  tanıdık kovada 0/5. Donuk dil modeli kolunun tasarım gerekçesinin projede
  **ilk kez** rastgele olmayan bir eksende destek bulduğu yer. Üç çekinceyle:
  M1 yükselerek değil M0 düşerek yetişiyor, etki küçük, ve beş tohumun 3.525
  çekimi 2.001 farklı çifte düşüyor (1,76× tekrar) — "5/5" beş bağımsız
  örneklem değil.
- **Asıl sınav yapılamadı.** Kimyasal olarak yeni kovada (<0,4) tohum başına
  yalnız **11** pozitif var, K51'in önceden sabitlenmiş 50 tabanının altında,
  o yüzden skor verilmiyor. Ekstrapolasyon iddiasının en çok önemli olduğu yer
  tam burası. Faz 4 ilaçları bu veride yakın analoglarla çevrili: 705
  pozitifin 519'u tanıdık, 175'i ilişkili, 11'i yeni.
- **B1'in başarısızlığı öğretici.** Ortanca sırası 214, rastgelenin
  277'sinden *iyi* — ama Recall@%1'i rastgelenin 0,05 katı. Listenin ortasında
  bilgili, **tepesinde rastgeleden kötü**: ilaçtan bağımsız tek bir sıralama
  her sorguda aynı yüksek afiniteli hedefleri tepeye koyar. Bir hipotez aracı
  için önemli olan tek yer tepe.
- **Ürün için dürüst okuma.** Ortanca çıkarılan pozitif 553 hedefin **165.**
  sırasında — ilk üçte birde, tepede değil. Recall@%1 ≈ 0,071, yani ilk ~6
  aday gösterildiğinde doğru hedefin yakalanma oranı **yüzde yedi civarı**.
  Rastgelenin altı katı ve taban sıfırken anlamlı, ama çoğu ilaç için doğru
  cevap tepede değil — ilan edilen oran bu cümleyle birlikte verilir. **Ve bu
  bir geri bulma oranı, keşif oranı değil.**
- **Yalnız zamandan bağımsız kip.** K50 sırayı sabitliyor; K63 RT-uygun çift
  sayısını 8 bulduğu için D6′-RT'nin pozitifi yok. Tasarım belgesinin kendi
  tablosunda kalan kip "örneklem büyük, **iddia zayıf**" olarak yazılı.

### Güven katmanı — tahmin aralıkları (K65)

Üretilen şey bir **tahmin aralığı**, güven aralığı değil: güven aralığı bir
parametreyi, bu bir sonraki gözlemi kapsar. Split-conformal, %80 düzeyinde,
yenilik kovası başına kalibre. Tam tablo:
[`15_confidence.md`](reports/tables/15_confidence.md).

| Rejim | aralık genişliği B1 | M0 | M1 |
| --- | --- | --- | --- |
| R1 | 3,03 | **2,13** | 2,07 |
| R2 | 3,16 | **2,62** | 2,74 |
| **R3** | 3,46 | 3,46 | 3,79 |
| RT | 3,27 | **2,84** | 3,05 |

- **Tek bir quantile kova içinde yanılıyor — ve bu deneyin sonucu.**
  Havuzlanmış kapsama her rejimde 0,797–0,801, yani split-conformal'ın
  marjinal garantisi tutuyor. Ama R1'de global quantile kimyasal olarak yeni
  kovada yalnız **%61** kapsıyor (tanıdık kovada %81). Kova başına kalibre
  edildiğinde nominalden ortalama sapma R1'de 0,085 → **0,015**, en kötü kova
  0,243 → **0,096**. Sebep mekanik: tek quantile çoğunluk kovasının
  artıklarıyla belirleniyor.
- **Kova etkisi modelin kusuru değil, verinin özelliği.** B1 molekülü hiç
  okumuyor, ama R1'de yeni kovadaki kapsaması **0,611** — M0'ın 0,612'siyle
  aynı yerde. "Kimyasal yenilik" etiketi "model için zor" değil, **"bu satır
  zor"** diyor. Dolayısıyla kova başına kalibrasyon modelin kalitesinden
  bağımsız olarak gerekli.
- **Görülmemiş hedefte aralık, uyarının kendisi.** R3'te M0'ın aralığı B1'in
  aralığıyla **birebir aynı** (3,46), M1'in ise **daha geniş** (3,79). Model
  aralığı daraltamıyor. Kullanıcı ±1,73 log birimlik bir aralık görüyor;
  dürüst okunuşu "bilmiyoruz". Ayrı bir uyarı metni gerekmiyor. Bu, K60–K62'nin
  bulgusunun ürün diline çevirisi.
- **Sinyal 2 en çok gerektiği yerde hesaplanamıyor.** Hedef güvenilirlik
  işareti kat dışı hesaplanıyor ve R1'de değerlendirilebilir hedeflerin
  %99'unda yeşil çıkıyor (565 hedefin yalnız 3'ü gri). Modelin başarısız
  olduğu yer görülmemiş hedefler, ama görülmemiş bir hedefin tanımı gereği kat
  dışı geçmişi yok. Boşluğu sinyal 3 kapatıyor. Ayrıca hedeflerin **%52'si**
  taban altında kaldığı için "değerlendirme yetersiz" işareti alıyor — bu
  "model burada iyi değil" ile aynı şey değil ve arayüzde ayrı duruyor.
- **Genişlikler literatür çıpasının üstünde.** %80 düzeyinde beklenen ~1,65
  pChEMBL birimi (Svensson ve ark.); en iyi durumda ~1,3 katındayız. Çıpa hedef
  değil, bağlam: ürünün dili buna göre kurulmak zorunda — **sıralama aracı,
  nokta tahmin aracı değil.**
- **Sınırlar.** K35 gereği yalnız basit sürüm uygulandı; dAD (yerel
  kalibrasyon) atıf verildi, uygulanmadı. R3'ün kapsaması olduğundan iyimser:
  kalibrasyon ve değerlendirme yarıları aynı görülmemiş hedefleri paylaşıyor,
  çünkü ayırmak değiştirilebilirliği bozardı. Bütün sayılar doğrulama
  katmanında, kilitli test kümesinden değil.

Ayrıntı ve bu sonuçlara varırken bulunup düzeltilen protokol hataları için
[`docs/decisions.md`](docs/decisions.md) K59–K76.

### Veri hattından çıkan bulgular / Pipeline findings

Model eğitilmeden, yalnız veri hattından çıkan sonuçlar:

- **"Görülmemiş bileşik" bölmesi iddia ettiği kadar zor değil.** Kümeleme
  tabanlı bölmede (R2) test bileşiklerinin **%81,7'si** eğitim kümesinde ≥0,40
  Tanimoto'da bir komşuya sahip, ortanca benzerlik 0,548 (beş tohumda
  0,805–0,828). Butina kümelemesi kümeler *arası* benzerliğe sınır koymaz, ve
  kaçak denetimi olmadan bu görünmez olurdu.
- **Aile dışı test verisinin yaklaşık yarısı kimyasal olarak tanıdık.**
  Kimyasal yenilik süzgeci aile başına kayıtların %40–56'sını atıyor.
- **Protein gömmeleri aile yapısını, aile hiç girdi olmadan kurtarıyor.**
  Aile içi kosinüs ortanca 0,871, aileler arası 0,782.
- **Güven skoru eşiği, bağlanma alanı temsili yüzünden zaten fiilen 9'du:**
  ChEMBL `predicted_binding_domains`'i yalnız doğrudan atanmış deneyler için
  hesaplıyor, dolayısıyla homolog (skor 8) kayıtların hiçbiri alan eşlemesi
  almıyor.

---

## Kurulum / Setup

```bash
py -3.12 -m venv .venv
.venv/Scripts/activate
pip install -r requirements.txt
```

MMseqs2 **gerekmiyor**: dizi kimliği 565 hedef için tam Smith-Waterman
hizalamasıyla hesaplanıyor (`biopython`). Donanım ve disk bütçesi
[`docs/setup_notes.md`](docs/setup_notes.md) içinde.

Verinin indirilmesi (ChEMBL 37, ~6 GB arşiv, ~30 GB açılmış):

```bash
python scripts/00_download_chembl.py --list
python scripts/00_download_chembl.py --version 37
```

Hattın sırayla koşturulması:

```bash
python scripts/01_inspect_chembl.py
python scripts/02_extract.py
python scripts/03_standardise_molecules.py
python scripts/04_build_dataset.py
python scripts/05_build_splits.py
python scripts/06_extract_embeddings.py
python scripts/07_baselines.py
python scripts/08_m0.py
python scripts/09_m1.py
python scripts/10_diagnostics.py
python scripts/11_rt_split.py
```

---

## Dizin yapısı / Layout

```
config/          config.yaml (tüm eşikler, gerekçeleriyle), families.yaml
src/dti/         kütüphane kodu
scripts/         numaralı hat aşamaları, sırayla çalıştırılır
tests/           330 test — havuzlama, benzerlik, bölme, metrik, konformal, servis
data/            indirilen ve türetilen veri — depoya girmez (.gitignore)
reports/tables/  tezdeki tablolar (TR/EN)
api/             aşama 9 servisi (FastAPI, M0 — torch yok)
web/             aşama 9 arayüzü (Angular, Görünüm A) — API onu kendisi servis eder
Dockerfile       iki aşamalı imaj; docker-compose.yml demonun 1. yedeği
docs/            tasarım, karar defteri (K1–K76), sürüm sabitleri
```

---

## Tasarım ilkeleri / Design invariants

Kodda da yazılı, burada bir kez toplanıyor:

1. **Her eşik `config/config.yaml`'de, gerekçesiyle durur.** `src/` içinde elle
   yazılmış kesme değeri yok — tez bu sayıları alıntılamak zorunda.
2. **Test kümesi bir kez açılır**, tüm modeller ve rejimler hazır olduğunda.
3. **Taban çizgileri her rejimde yeniden fit edilir**, yalnız o rejimin izin
   verdiği eğitim verisiyle. B1'i tüm veriden hesaplayıp başka rejimde
   kullanmak kaçaktır.
4. **Kaçak denetimi birincil sonuçtur**, destekleyici istatistik değil.
   Bölmeler arası özdeş molekül sayısı, en yüksek Tanimoto ve en yüksek dizi
   kimliği olmadan hiçbir skor yorumlanamaz.
5. **Eşikler veriye bakılmadan sabitlenir.** Sonradan seçilen eşik, katılık
   iddiasını yok eder.
6. **Her aşama kendi çıktısını diske yazar**, tekrarlanabilir, ve kaç kayıt
   düşürdüğünü tabloya yazar.
7. **Aile etiketi model girdisi değildir** — yalnız gruplandırma ve
   değerlendirme için kullanılır.

Her kararın gerekçesi [`docs/decisions.md`](docs/decisions.md) içinde numaralı
kayıt olarak duruyor (K1–K76), ölçümleriyle birlikte — ikisi kendi hatamı
düzeltme kaydı.

---

## Donanım / Hardware

Tek NVIDIA RTX 4050 Laptop, **6 GB VRAM**. ESM-2 650M yalnız donuk çıkarım için
kullanılabilir; ESM-2 3B ve ESM-2 ince ayarı kapsam dışı. Mimarinin donuk gömme
+ sığ başlık olması bu kısıtın sonucu — ve aynı zamanda ürün tarafının CPU'da
çalışabilmesinin sebebi, çünkü 565 hedef gömmesi 1,4 MB'lık bir dosya.

---

## Lisans / Licence

Kod [MIT](LICENSE) ile lisanslı. **Veri MIT kapsamında değil** — ChEMBL
CC BY-SA 3.0 (atıf + share-alike) ve model kontrol noktalarının lisansları
[`NOTICE.md`](NOTICE.md) içinde.

Code is [MIT](LICENSE). The data is NOT: see [`NOTICE.md`](NOTICE.md) for
ChEMBL's CC BY-SA 3.0 terms and the model checkpoint licences.

## Veri kaynağı, lisans ve atıf / Data, licence and attribution

Bu depo **veri içermez**; veri `scripts/00_download_chembl.py` ile kaynağından
indirilir. Sabitlenen sürümler ve SHA-256 değerleri
[`docs/versions.md`](docs/versions.md) içinde.

- **ChEMBL 37** — EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
  ChEMBL'den türetilmiş veri dağıtılırsa aynı lisans koşulları geçerlidir
  (share-alike).
- **ESM-2** (`facebook/esm2_t33_650M_UR50D`) — MIT.
- **ChemBERTa-2** (`DeepChem/ChemBERTa-77M-MTR`) — **depoda beyan edilmiş
  lisans yok**; MIT varsayılmamalı, açık soru olarak izleniyor.

Model kontrol noktaları commit hash'leriyle sabitlenmiştir; gerekçesi ve
değerleri `docs/versions.md` içinde.

---

## Dondurulan çalışma / Frozen earlier work

Proje önce **aileler arası genellenebilirlik** sorusu olarak tasarlandı: bir
DTI modeli eğitimde hiç görmediği bir protein ailesine aktarılabilir mi? O soru
iptal edilmedi, **donduruldu** — altyapısı (aile dışı R4a/R4b bölmeleri, 65
bölme dosyası, transfer deney tasarımı) olduğu gibi duruyor.

Durduğu nokta `v0-transfer-frozen` etiketiyle işaretli. Tasarımı
[`docs/00_project_design_tr_rev2.md`](docs/00_project_design_tr_rev2.md),
ürüne geçiş gerekçesi
[`docs/00_proje_tasarimi_v2_urun.md`](docs/00_proje_tasarimi_v2_urun.md)
içinde.

---

## Ürün belgeleri / Product documentation

| Belge | Ne anlatıyor |
| --- | --- |
| [`docs/03_servis.md`](docs/03_servis.md) | Servis katmanı: paket sözleşmesi, uçlar, arayüz, paketleme |
| [`docs/04_demo_yedekleri.md`](docs/04_demo_yedekleri.md) | Savunma günü için üç yedek, video senaryosu ve slayt listesi |
| [`docs/05_model_karti.md`](docs/05_model_karti.md) | Servis edilen modelin kartı: ne iddia etmediği, ölçülen başarımı, sınırları |
| [`docs/06_veri_karti.md`](docs/06_veri_karti.md) | Veri kartı: kaynak, süzme adımları, bilinen eğrilikler, lisans |
| [`docs/07_api.md`](docs/07_api.md) | API belgesi: uçlar, alanlar, hata halleri |
| [`NOTICE.md`](NOTICE.md) | Üçüncü taraf lisanslar ve ChEMBL atfı |
