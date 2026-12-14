# Model kartı — M0 (servis edilen model)

Bu kart **servis edilen** modeli anlatır. Tezde üç taban çizgisi (B1–B3) ve iki
model (M0, M1) ölçüldü; dağıtıma giren M0'dır (K69). M1'in kartı tezde, bu
kartın kapsamı dışında.

| | |
| --- | --- |
| Model | M0 — ECFP4 (2.048 bit) + amino asit kompozisyonu (20) + 3-mer frekansları (8.000) → LightGBM |
| Özellik sayısı | 10.068; satır başına ~321 sıfırdan farklı değer |
| Parametreler | `n_estimators=600`, `learning_rate=0.05`, `num_leaves=63`, `min_child_samples=50`, `feature_fraction=0.3`, `lambda_l2=1.0` |
| Ayarlama | **Yok.** Parametreler `config/config.yaml`'da sabit; arama ve erken durdurma yok, ikisi de M0'ın skorlandığı doğrulama kümesini okumak zorunda kalırdı |
| Girdi | Bir molekül: kanonik SMILES veya paketin tanıdığı bir ChEMBL molekül kimliği |
| Çıktı | Kapsamdaki hedeflerin sıralı listesi; her satırda tahmin edilen pChEMBL ve dört ayrı sinyal |
| Çıkarım maliyeti | Tek LightGBM çağrısı, 565 satır. Torch yok |
| Sürüm | Paketin `manifest.json`'ı: `bundle_version`, `fit_seed`, kalibrasyon rejimi ve tohumu |

## Ne iddia etmiyor

> **K27 — Ürün hiçbir çıktıda terapötik fayda iddia etmez; çıktı birimi, yönü
> bilinmeyen bir bağlanma hipotezidir.**

Bu cümle bir dipnot değil: paketin içinde duruyor, API tahmin taşıyan her
yanıtta gönderiyor ve arayüz onu arama kutusunun üstünde basıyor.

Buradan **çıkarılamayacak** şeyler:

- Bir molekülün bir hastalıkta işe yarayacağı. Model hastalık görmedi; hastalık
  katmanı projede yok (aşağıda, kapsam dışı).
- Etkinin yönü. Agonist mi antagonist mi, model bilmiyor. `action_type` yalnız
  **bilinen** çiftlerde, ChEMBL'in kendi kaydından gösteriliyor.
- Bir molekülün bir hedefe bağlanmayacağı. Veride gerçek inaktif kayıt yok:
  ölçülmemiş bir çift negatif değil, bilinmiyor (K52).
- Bir ailenin "daha zayıf bağlandığı". Aileler arası ortalama farkının %42'ye
  kadarı ölçüm türü bileşiminden geliyor (K58).

Ürünün vaadi K67'de yazılı: **geri getirme ve önceliklendirme.** Bir ilacın
bilinen hedefini geri bulmak keşif değildir.

## Eğitim verisi

ChEMBL 37'den türetilmiş 283.353 hedef–bileşik çifti, 565 hedef, 190.339
molekül, 5 aile. Ayrıntı ve bilinen eğriliği: `docs/06_veri_karti.md`.

## Ölçülen başarım

**Bu bölümdeki her sayı DOĞRULAMA kümesinden.** Kilitli test kümesi tek
seferlik ve bu kart yazıldığında henüz açılmamıştı. Test sayıları açıldığında
aşağıdaki "Kilitli test" bölümüne yazılacak; doğrulama satırları silinmeyecek,
çünkü ikisinin farkı tezin kendisi.

### Regresyon, beş tohumun ortalaması ± standart sapma

`en iyi taban`: o rejimdeki en iyi B1/B2/B3 RMSE'si. `fark` negatifse M0 tabanı
geçiyor.

| Rejim | Ne ölçüyor | M0 RMSE | en iyi taban | fark |
| --- | --- | --- | --- | --- |
| R1 | rastgele bölme | 0.849 ± 0.003 | 1.166 | **-0.316** |
| R2 | görülmemiş bileşik | 1.031 ± 0.018 | 1.218 | **-0.187** |
| R3 | görülmemiş hedef | 1.331 ± 0.064 | 1.309 | +0.022 |
| RT | zamansal (yalnız doğrulama, K66) | 1.101 ± 0.002 | 1.242 | **-0.141** |
| R4a/R4b, 5 aile | dışarıda bırakılan aile | 0.793 – 0.845 | 1.144 – 1.181 | -0.374 – -0.324 |

**R3 bu tablonun en önemli satırı.** Görülmemiş bir hedefte M0 tabanı
geçmiyor: Pearson 0.183 ± 0.117, yani tohumlar arası yayılım etkinin kendisi
kadar büyük. Ürün yeni bir hedefe genelleme iddiası taşımıyor, çünkü ölçüm
böyle bir iddiayı desteklemiyor.

### Geri getirme (K52'nin birincil ölçütü)

Anotasyonlu pozitiflerin geri bulunması; aday havuzu süzülmüş, eşitlikler
ortalama sırayı alıyor. 705 sorgu.

| Model | Recall@%1 | MRR | NDCG@20 | ortanca sıra |
| --- | --- | --- | --- | --- |
| rastgele | 0.011 ± 0.000 | 0.013 | 0.013 | 277.0 |
| B1 | 0.001 ± 0.001 | 0.008 | 0.003 | 214.0 |
| **M0** | **0.071 ± 0.007** | 0.052 ± 0.003 | 0.064 ± 0.003 | 165.0 ± 5.7 |
| M1 | 0.059 ± 0.010 | 0.044 ± 0.006 | 0.054 ± 0.009 | 165.2 ± 4.7 |

M0 rastgeleyi yaklaşık altı kat geçiyor ve M1'i geçiyor — M0'ın servis edilen
model olmasının ölçüm tarafındaki gerekçesi bu. Ama ortanca sıra 165: ürün bir
kısa liste üretiyor, bir cevap değil.

Yeni kovada (Tanimoto < 0.4) **skor verilmiyor**: 11 sorgu var, K51'in 50
tabanının altında. Atlanmadı, yok diye yazıldı.

### Kalibrasyon (sinyal 3)

Bölünmüş konformal, düzey 0.80, kova başına. Servis edilen aralık RT
kalibrasyonundan geliyor.

| Kova | n | kapsama | genişlik |
| --- | --- | --- | --- |
| tümü | 25.907 | 0.800 | 2.84 |
| ilişkili (0.4–0.7) | 15.236 | 0.800 | 2.79 |
| tanıdık (≥0.7) | 5.446 | 0.797 | 2.74 |
| yeni (<0.4) | 5.225 | 0.803 | 3.11 |

Kova başına kalibrasyon hedefi tutuyor: yeni moleküllerde aralık geniş**liyor**,
kapsama düşmüyor. Global kipte yeni kovanın kapsaması %61'e kadar düşüyor —
arayüzde kova başına kipin kullanılmasının sebebi bu.

### Kilitli test

*Henüz açılmadı.* Tek seferlik; K68 iç durdurma kümesini aile-gruplu
sabitliyor. Koşu bitince `reports/tables/09_baselines.md`, `10_m0.md` ve
`11_m1.md` test satırlarıyla yeniden yazılacak ve bu bölüm o sayılarla
dolacak. **O güne kadar ürünün hiçbir yerinde test sayısı kullanılmayacak.**

## Dört sinyal

Tek bir güvenilirlik rozetine **toplanmıyorlar** — bu teknik bir zorunluluk,
üslup tercihi değil: ikisi iki ayrı durumu karşılıyor.

| Sinyal | Neyi anlatıyor | Nasıl hesaplanıyor | Bilinen boşluğu |
| --- | --- | --- | --- |
| Kimyasal yenilik | Molekülün | Eğitim moleküllerine en yüksek ECFP4 Tanimoto'su; kesimler 0.4 ve 0.7 | — |
| Hedef güvenilirliği | Hedefin | Kat dışı koşuda B1'i geçme oranı, Wilson %95, 30 tahmin tabanı | 565 hedefin 295'inde taban tutmuyor → "değerlendirme yetersiz" (%52) |
| Aralık | İkisinin birleşimini | Bölünmüş konformal, kova başına, düzey 0.80, 100 kalibrasyon tabanı | Taban altındaki kovada sayı yerine gerekçe |
| Kanıt | Ne ölçülmüş olduğunu | En yakın **ölçülmüş** analoglar, gerçek değerleriyle | Tahmin değil, ölçüm; yorum okuyucunun |

Hedef güvenilirliği işareti **en çok gerektiği yerde hesaplanamıyor**:
görülmemiş bir hedefin tanımı gereği kat dışı geçmişi yok. O boşluğu sinyal 3
kapatıyor — R3'te aralık B1'inki kadar geniş kalıyor ve uyarıyı o veriyor.

## Kapsam

**İçinde:** 565 hedef, 5 aile (GPCR, kinaz, proteaz, nükleer reseptör, iyon
kanalı). Kapsam `/api/scope` ucundan okunabiliyor.

**Dışında:**

- Listede olmayan her hedef. Kapsam dışı hedef 404 dönüyor, tahmin
  uydurulmuyor.
- Hastalık anotasyonu. Open Targets katmanı (K32'nin kapsama satırıyla
  birlikte) projede **yok**. Etiket endikasyonundan farklı alana düşen alt küme
  bu yüzden raporlanmadı.
- Serbest metin ilaç adı. Pakette eşanlamlı tablosu yok; adı molekule tahminle
  eşlemek yanlış molekülle eksiksiz ve kendinden emin bir profil üretirdi.
- Okunamayan molekül. 422 dönüyor, sıfır bitli parmak izi modele girmiyor.

## Lisans ve atıf

Kod MIT (`LICENSE`). Veri ve ondan türetilen her tablo ChEMBL 37'den geliyor,
**CC BY-SA 3.0**: atıf zorunlu, share-alike maddesi var ve MIT'ten
devralınmıyor. Ayrıntı `NOTICE.md`'de; atıf metni paketin manifest'inde ve
`/api/limits` yanıtında.

> Veri kaynağı: ChEMBL 37, EMBL-EBI, CC BY-SA 3.0. https://www.ebi.ac.uk/chembl/

Model kontrol noktaları M1'e ait ve servis edilmiyor; ChemBERTa-2'nin lisansı
**beyan edilmemiş** (`NOTICE.md`). Beyan yokluğu izin anlamına gelmez.
