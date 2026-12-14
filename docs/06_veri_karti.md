# Veri kartı — ChEMBL 37 türevi hedef–bileşik kümesi

Bu kart ürünün ve tezin altındaki veriyi anlatır: nereden geldiği, nasıl
süzüldüğü, bilinen eğrilikleri ve bu veriden **kurulamayacak** cümleler.

**Bu depo veri içermez.** Veri `scripts/00_download_chembl.py` ile kaynağından
indiriliyor; sabitlenen sürüm ve SHA-256 değerleri `docs/versions.md`'de.

| | |
| --- | --- |
| Kaynak | ChEMBL 37, EMBL-EBI |
| Lisans | **CC BY-SA 3.0** — atıf zorunlu, share-alike maddesi var |
| Satır | Bir hedef–bileşik çifti; tekrarlı ölçümler **medyanla** birleştirilmiş |
| Bileşik kimliği | Kanonik SMILES, ChEMBL kayıt numarası değil |
| Hedef kimliği | ChEMBL hedef kimliği; dizi UniProt'tan |
| Etiket | pChEMBL (−log10 M), sürekli |
| Büyüklük | 283.353 çift, 565 hedef, 190.339 molekül |
| Kapsam | 5 aile: GPCR, kinaz, proteaz, nükleer reseptör, iyon kanalı |

## Aile dağılımı

| Aile | Çift | Hedef | Bileşik | pChEMBL ortanca | Çift/hedef (ortanca) |
| --- | --- | --- | --- | --- | --- |
| GPCR | 122.142 | 175 | 79.880 | 7.04 | 318 |
| Kinaz | 85.163 | 235 | 55.287 | 6.99 | 130 |
| Proteaz | 39.639 | 89 | 28.304 | 6.80 | 182 |
| İyon kanalı | 19.545 | 35 | 18.756 | 6.20 | 69 |
| Nükleer reseptör | 16.864 | 31 | 12.391 | 6.75 | 238 |
| **Toplam** | **283.353** | **565** | **190.339** | **6.92** | |

Dağılım dengesiz ve bu bir kusur değil, ChEMBL'in kendisi böyle: GPCR'ler
çiftlerin %43'ü, nükleer reseptörler %6'sı. R4 rejimlerinin aile bazında
raporlanmasının sebebi bu.

## Nasıl süzüldü

3.977.865 ham biyoaktivite kaydından 283.353 çifte. Her adım ve düşen kayıt
sayısı `reports/tables/03_drop_table.md`'de; başlıca kesimler:

| Adım | Kalan | Düşen |
| --- | --- | --- |
| Aile sınıfı eşleşen tüm kayıtlar | 3.977.865 | — |
| Deney güven skoru eşiğin üstünde (tek proteine atanmış) | 2.654.404 | 1.323.461 |
| Ölçüm türü Ki / Kd / IC50 | 1.026.569 | 1.627.835 |
| Standart birim nM | 997.432 | 29.137 |
| İlişki işareti kesin (=), sansürlü kayıtlar dışarıda | 749.081 | 248.351 |
| pChEMBL mevcut, bayraksız, makul aralıkta, SMILES ve dizi var | 739.699 | 9.382 |

Sansürlü kayıtların (`>`, `<`) dışarıda bırakılması bilinçli: bir `>10 μM`
kaydı "etkisiz" demek değil, "bu deneyde ölçülemedi" demek. Etiket olarak
kullanılsaydı modele yanlış bir tavan öğretirdi.

## Bilinen eğrilikler

**1. Gerçek inaktif kayıt yok (K52).** Veride yalnız ölçülmüş çiftler var.
Ölçülmemiş bir çift **negatif değil, bilinmiyor**. Bu yüzden geri getirme
tablosunda "zenginleşme" denmiyor; o dil aday havuzunun geri kalanını negatif
gösterir ve metriği olduğundan güçlü yapardı.

**2. Aileler arası fark biyoloji değil (K58).** Aile ortalamalarının yayılımının
**%42'ye kadarı** ölçüm türü bileşiminden geliyor. Aynı çiftte IC50, Ki/Kd'nin
0,48 log birim altında kalıyor ve IC50 oranı aileye göre %30 ile %85 arasında
değişiyor. Ki/Kd-yalnız çiftlerde yayılım 0,716'dan 0,452'ye düşüyor ve
ailelerin **sıralaması değişiyor** — iyon kanalları en düşükten neredeyse en
yükseğe çıkıyor.

> Bu veriden **"X ailesi daha zayıf bağlanıyor"** türünde bir cümle kurulamaz.
> R4'teki üç RMSE varyantı (ham, ortalama-kaydırmalı, lineer kalibrasyonlu) hâlâ
> gerekli, çünkü model gerçekten bu yayılımla karşılaşıyor.

**3. Aynı çift birden çok kez ölçülmüş olabiliyor.** 47.766 çiftte birden fazla
ölçüm var; 13.896'sı tutarsız işaretli (4. ablasyon bunları düşürüyor), 11.456'sı
ölçüm türü karıştırıyor (3. ablasyon). Ana kümede tekrarlar medyanla
birleştiriliyor.

**4. Yayın yanlılığı.** ChEMBL yayımlanmış ölçümlerden oluşuyor. Çalışılmış
hedefler aşırı, çalışılmamışlar hiç temsil ediliyor; hedef başına çift sayısının
ortancası 28, yani dağılımın yarısı ince. Hedef güvenilirliği işaretinin 565
hedefin 295'inde "değerlendirme yetersiz" demesinin sebebi doğrudan bu.

**5. Kimyasal alan dar.** 190.339 molekül ilaç benzeri kimyanın küçük bir
bölgesinde toplanıyor. Geri getirme tablosunda yeni kovada (Tanimoto < 0.4)
yalnız 11 sorgu düşüyor — o kova için skor verilmiyor (K51).

## Bölmeler

13 rejim × 5 tohum = 65 bölme dosyası, `data/splits/` altında
`<rejim>_seed<N>.parquet` adlarıyla. Bölme dosyaları da depoya girmiyor;
`scripts/05_build_splits.py` yeniden üretiyor.

| Rejim | Ne tutuyor | Test oranı (tohum 0) |
| --- | --- | --- |
| R1 | rastgele | %15.0 |
| R2 | görülmemiş bileşik | %15.1 |
| R3 | görülmemiş hedef (test hedefi: 87) | %24.3 |
| R4a / R4b | dışarıda bırakılan aile | %20 – %43 |
| RT | zamansal — **yalnız doğrulama** (K66) | — |

Kaçak denetimi `reports/tables/07_leakage_audit.md`'de: her rejim için eğitim ve
test arasındaki bileşik, hedef ve kümelenme örtüşmesi sayılıyor.

## Türetilmiş veriyi dağıtırken

Servis paketindeki dört dosya (`measurements.parquet`, `fingerprints.npy`,
`reliability.parquet`, `targets.parquet`) **ChEMBL'den türetilmiştir.** Bunları
dağıtan herkese aynı yeniden dağıtma hakkını vermek zorundasınız; bu koşul
MIT'ten devralınmıyor, MIT yalnız kodu kapsıyor.

Atıf metni, türetilmiş veri dağıtılan her yerde:

> Veri kaynağı: ChEMBL 37, EMBL-EBI, CC BY-SA 3.0. https://www.ebi.ac.uk/chembl/

Bu yüzden atıf paketin `manifest.json`'ının içinde duruyor, `/api/limits`
ucundan okunabiliyor ve atıfsız bir paket `src/dti/artifacts.py` tarafından
**yüklenmiyor**. Ayrıntı `NOTICE.md`'de.

## Hastalık katmanı — ikinci bir kaynak (K75, K76)

Paketin seçime bağlı dokuzuncu dosyası `diseases.parquet` ChEMBL'den değil,
**Open Targets Platform 26.09**'dan geliyor (çekim 2026-12-14). Kapsamdaki 565
hedefin 565'i de eşleşti (%100); eşleme zinciri ChEMBL hedef → UniProt
accession → Ensembl gen → Open Targets ve her isabet, Open Targets'ın kendi
`uniprot_swissprot` kimliği sorulan accession'a eşit olduğu için kabul edildi.
Ölçüm: [`reports/tables/16_hastalik_katmani.md`](../reports/tables/16_hastalik_katmani.md).

**Lisans ayrı işliyor.** Platform CC0, ama ilişkileri besleyen kaynakların
kendi lisansları var. Bu yüzden her ilişki satırı kaynak kırılımını taşıyor
(`datasources`, `datasource_scores`) ve arayüz onu gizlemiyor: "hangi kanıt"
sorusu bir skorun tek başına cevaplayamadığı soru.

**Bunlar tam olarak "hastalık" değil.** Open Targets'ın kendi deyimiyle
hedef–**özellik** ilişkileri: en kalabalık terapötik alan 4.378 satırla
`phenotype` ve içinde GWAS'tan gelen *saç rengi*, *alkol tüketimi* gibi
satırlar var. Arayüzde her satırın yanında alan adı yazılı.

**Skorlar sürüme bağlı.** Open Targets ilişki skorlarını her veri sürümünde
yeniden hesaplıyor, yani buradaki her sayı 26.09'a ait. Sürüm paketin
manifest'inde ve `/api/diseases` yanıtının içinde dolaşıyor.

## Kişisel veri

Yok. Veri kümesinde insan deneği, hasta kaydı veya kişiye bağlanabilir hiçbir
alan bulunmuyor; satırlar moleküller ve protein dizileri.
