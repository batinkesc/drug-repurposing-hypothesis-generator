# 16 · Hastalık katmanı — Open Targets eşlemesi

Zincirin son halkası: tahmin edilen bir hedef tek başına *ne için*
sorusuna cevap vermiyor. Zincir ChEMBL hedef → UniProt accession →
Ensembl gen → Open Targets. K32 bu zincirin **kapsam oranının
ölçülmesini** istiyor; ilk tablo odur.

Open Targets veri sürümü **26.09**, API 26.9.0, çekim tarihi 2026-12-14.

## Eşleme kapsamı

| Adım | Sayı | Oran |
| --- | ---: | ---: |
| Kapsamdaki hedef (benzersiz accession) | 565 | — |
| Ensembl genine eşlenen | 565 | %100.0 |
| En az bir ilişkisi olan | 565 | %100.0 |

Kayıp yok. Tasarımın *"kapsam düşük çıkarsa katman yalnız eşlenebilen
hedeflerde gösterilir"* yedek planı bu sürümde gerekmedi; sayı,
sonraki bir sürümde düşerse görünsün diye yazılı duruyor.

Eşleme **doğrulanmış**: bir isabet ancak Open Targets'ın kendi
`uniprot_swissprot` kimliği sorulan accession'a eşitse kabul ediliyor.
`mapIds` bir arama ucu, yani tanımadığı bir accession için de en iyi
tahminlerini döndürüyor. Doğrulanmamış bir isabet başka bir genin
hastalıklarını bu hedefe asardı; satır kusursuz görünürdü ve aşağıda
hiçbir şey fark etmezdi.

## Ne saklanıyor

Hedef başına skoru en yüksek **20** ilişki. Tam liste değil ve
bunu saklamıyoruz: kapsamdaki hedeflerin ilişki sayısı **ortanca
496**, en az 36, en çok
5.860. Ürün bir hedefin hastalık bağlamını
gösteriyor, katalog değil.

Toplam **11.300** hedef–ilişki satırı, **2.315** benzersiz terim.
Her satır kaynak kırılımını taşıyor, çünkü platform CC0 ama kaynakları
kendi lisanslarıyla geliyor.

İlişki skoru dağılımı: ortanca 0,266, çeyrekler 0,099–0,437, en yüksek 0,893.

## Terapötik alanlar

| Alan | Satır |
| --- | ---: |
| phenotype | 4.378 |
| cancer or benign tumor | 3.393 |
| genetic, familial or congenital disease | 2.344 |
| nervous system disorder | 1.957 |
| gastrointestinal disease | 1.517 |
| endocrine system disorder | 1.468 |
| cardiovascular disorder | 1.070 |
| reproductive system or breast disease | 1.065 |

## Sınırlar

**Bunlar "hastalık" değil, Open Targets'ın kendi deyimiyle hedef–özellik
ilişkileri.** En kalabalık alanın `phenotype` olması bundan: GWAS'tan
gelen *saç rengi* ya da *alkol tüketimi* gibi satırlar da bu tabloda. Bir
hastalık adı bekleyip özellik adı görmek şaşırtıyor; arayüzde alan adı
satırın yanında yazılı duruyor, böylece hangi tür terim olduğu görülüyor.

İlişki skoru ile tahmin edilen aktivite **çarpılmıyor ya da toplanmıyor**:
ikisi farklı türden kanıt ve birleşik bir skorun bilimsel gerekçesi yok.
İki ayrı sütun olarak duruyorlar, arayüz birine ya da öbürüne göre
sıralıyor, karışımına göre hiç.

Bir ilişki skoru hedefin o hastalık için klinik olarak doğrulandığını
söylemez; kanıtı sıralar. **Bir hastalıkla ilişkili hedefe bağlanan bir
ilaç o hastalığı kötüleştirebilir** — bağlanma yönü bu katmanda da
bilinmiyor. Open Targets sekiz kaynak için yön değerlendirmesi sunuyor,
ama o kanıt kayıtlarının içinde; bu çekim ilişki satırlarıyla sınırlı.
