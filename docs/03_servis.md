# Aşama 9 — servis katmanı

Görünüm A'nın motoru bir HTTP servisi olarak. Bu belge ne dağıtıldığını, neyin
kasten dışarıda bırakıldığını ve hangi kararın nereye düştüğünü yazar.

## Servis edilen model: M0 (K69)

K69 servis modelini M0 olarak sabitliyor. Gerekçe dağıtım tarafında: M1 tezin
motoru ve ölçüm katmanında kalıyor, ama onu servis etmek ESM-2 ile
ChemBERTa-2'yi dağıtım imajına sokmak demek — kendi ölçümleri M0'ı bu bedeli
ödeyecek kadar geçmeyen bir model için. Dolayısıyla:

- Servis **torch import etmiyor.** `src/dti/predict.py` Tanimoto'yu kendi
  hesaplıyor; `dti.similarity` torch'a bağlı olduğu için oradan alınmadı.
- Çıkarım anında çalışan tek şey LightGBM: 565 satır, bir çağrı.
- 6 GB VRAM kısıtı eğitim tarafında kaldı, ürüne hiç bulaşmadı.

## Paket (bundle)

`scripts/14_export_service_artifacts.py` yazıyor, `src/dti/artifacts.py`
okuyor, `data/service/` altında duruyor. Sekiz zorunlu dosya, bir de seçime
bağlı olan:

| Dosya | Ne |
| --- | --- |
| `manifest.json` | sürüm, model, tohum, düzey, kova sınırları, lisans, iddia sınırı |
| `m0.joblib` | servis edilen LightGBM |
| `targets.parquet` | kapsamdaki hedefler; `train_mean`/`train_sd` ikinci sıralama ekseni için |
| `protein_features.npz` | hedeflerin k-mer + bileşim öznitelikleri, `targets` ile aynı satır sırasında |
| `fingerprints.npy` | ECFP4 bitleri; yenilik işareti ve kanıt paneli bundan |
| `measurements.parquet` | ölçülmüş çiftler, gerçek değerleriyle — kanıt panelinin verisi |
| `reliability.parquet` | sinyal 2, kat dışı koşudan okunmuş |
| `calibration.json` | sinyal 3, kova başına yarıçap |
| `diseases.parquet` | **seçime bağlı** — hastalık katmanı, Open Targets ilişkileri (K75, K76) |

**Hastalık katmanı seçime bağlı, ama beyanlı.** Katman, ölçüm boru hattının
hiç yapmadığı bir ağ çağrısına dayanıyor; `15_pull_disease_layer.py`
koşturulmamış bir makinede dışa aktarılan paket eskiden sunduğu her tahmini
sunmaya devam ediyor. Ama "bu pakette katman var mı?" sorusunu dosya sistemi
değil manifest cevaplıyor: tablo ile künyesi birlikte yolculuk ediyor, beyan
edilip dosyası bulunmayan katman yüklemede adıyla patlıyor, beyan edilmemiş
tablo yok sayılıyor (K76).

**Paket bir sözleşme, bir klasör değil.** Her okuyucu `load_bundle`'dan geçer;
`BUNDLE_VERSION` tutmayan paketi okumayı reddeder. Korunan hata şu: tanıdık bir
ad altındaki bayat bir tablo, iyi bir sayıdan ayırt edilemeyen bir sayı
üretir.

**Türetilmiş ChEMBL verisi lisansıyla birlikte dolaşır.** Ölçüm tablosu,
komşuluk indeksi ve güvenilirlik tablosu ChEMBL'den türetilmiştir (CC BY-SA
3.0), bu yüzden atıf ve share-alike notu manifest'in içindedir ve atıfsız bir
paket yüklenmez. API bunları `/api/limits` altında da veriyor.

## Dışarıda bırakılanlar, gerekçeleriyle

- **Sinyaller burada yeniden hesaplanmıyor.** Sinyal 2
  `target_reliability.parquet`'ten, aralık yarıçapları
  `confidence_runs.parquet`'ten geliyor; ikisini de `13_confidence.py` kat dışı
  doğrulama satırlarından yazdı. Servisin kendi fit'inden yeniden hesaplamak
  ikisini de tam uyarması gereken yerde iyimser gösterirdi — sinyal 2 için
  tasarımın 4. kuralı, sinyal 3 için kalibrasyonun bütün anlamı.
- **Etki yönü tahmin edilmiyor.** `action_type` yalnız **bilinen** çiftlerde,
  ChEMBL'in kendi kaydından gösteriliyor. Alan `dataset.parquet`'te olmadığı
  için ChEMBL dökümünden çekiliyor; döküm diskte değilse sütun boş gidiyor ve
  manifest bunu `direction_source: "absent"` olarak yazıyor — arayüzün bir
  paneli sessizce kaybetmesindense görünür bir boşluk.
- **Serbest metin ilaç adı çözülmüyor.** Pakette eşanlamlı tablosu yok, ve bir
  adı molekule tahminle eşlemek tam da bu projenin başka yerlerde reddettiği
  sessiz ikame olurdu: yanlış molekül, eksiksiz ve kendinden emin bir yanlış
  profil üretir. Sorgu ya SMILES ile ya da paketin tanıdığı bir ChEMBL molekül
  kimliğiyle yapılıyor.
- **Dört sinyal tek bir rozete indirgenmiyor.** Kimyasal yenilik molekülün,
  hedef güvenilirliği hedefin, aralık ikisinin birleşiminin durumunu anlatıyor.
  Tek skora toplamak hangisinin bozuk olduğunu saklardı.

## Karar defterine geçen iki seçim

Bu ikisi tasarım belgesinden doğrudan çıkmıyordu; koda girdiler ve 14 Aralık
2026'da karar numaralarını aldılar:

1. **Servis edilen aralık RT'nin kalibrasyonundan geliyor (K72).**
   `service.calibration_regime`, çünkü zamansal bölme bu projede dağıtıma en
   yakın ölçüm ve ürünün ilan edilen isabet oranı zaten oradan okunuyor;
   aralığın da aynı yerden gelmesi tutarlı. Rejim, varyant ve tohum manifest'e
   yazılıyor, yani servis edilen bir aralık her zaman onu üreten koşuya kadar
   izlenebiliyor. K66 RT'yi doğrulamada bıraktığı için bu bir doğrulama
   ölçümü: servis edilen aralık hiçbir test sayısı ima etmiyor.
2. **Servis edilen fit bütün satırları görüyor (K71).** Planın İP1 maddesi
   "yalnız train + val" diyordu, ama öyle bir küme yok: 75 bölme dosyası
   tarandığında test katlarının **birleşimi veri setinin %100'ü** çıkıyor
   (her rejim kendi test katını kendi çiziyor, RT'ninki 8 satır, R4a_gpcr'ninki
   122.142). Kural harfiyen uygulansaydı fit sıfır satırla kalırdı. Manifest
   `fit: "all_rows"` ve bir not taşıyor, böylece kimse bir servis tahminini
   kat dışı sanamaz. Kuralın amacı — kilitli teste sızıntı olmaması — başka
   yerden korunuyor: tez sayıları 07/08/09'dan geliyor, sinyal 2 kat dışı
   olmadan hesaplanmayı reddediyor, yarıçap da RT'den okunuyor. Bedeli
   K71'de açıkça yazılı: **dağıtılan modelin kendi isabeti ölçülmüyor.**

Tohum yayılımı aralığa **katılmıyor** (`confidence:` bunu yasaklıyor):
yarıçap servis edilen modelin kendi tohumundan alınıyor, öbür tohumlarınki
manifest'te bağlam olarak duruyor.

## Çalıştırma

```bash
python scripts/13_confidence.py            # sinyal 2 ve 3'ün kaynağı, önce
python scripts/14_export_service_artifacts.py --dry-run
python scripts/14_export_service_artifacts.py
cd web && npm ci && npm run build && cd ..   # arayüzü bir kez derle
uvicorn api.main:app --host 127.0.0.1 --port 8000
```

`--dry-run` her tabloyu kurup denetler, hiçbir şey yazmaz. Derlenmiş arayüz
`web/dist/` altına düşüyor ve API onu kendi kökü olarak servis ediyor; yani
çalışan tek süreç `uvicorn`, ayrı bir web sunucusu yok. Geliştirirken
`cd web && npm start` ayrı bir süreç açıyor ve `/api`'yi `proxy.conf.json`
üzerinden 8000'e yolluyor.

## Uçlar

| Uç | Ne döndürür |
| --- | --- |
| `GET /health` | paket yüklendi mi, ne servis ediliyor |
| `GET /api/limits` | iddia sınırı (K27), lisans, ürünün asla söylemedikleri, ölçülmüş kapsama |
| `GET /api/scope` | kapsamdaki hedefler, aile bazında |
| `POST /api/view-a` | sıralanmış hedef profili, dört sinyaliyle |
| `GET /api/evidence` | bir hedef için en yakın **ölçülmüş** analoglar |
| `GET /api/diseases` | bir hedefin hastalık/özellik ilişkileri (K75, K76) |

**Tahmin taşıyan her yanıt iddia sınırını da taşıyor.** K27 arayüzün altındaki
bir dipnot değil: cümle paketten gelip JSON'un içinde yolculuk ediyor, böylece
yalnız satırları çizen bir istemcinin elinde de duruyor.

Hata halleri yanıttır, 500 değil: okunamayan molekül gerekçesiyle 422,
kapsamda olmayan hedef 404, kalibrasyon tabanının altındaki yenilik kovası ise
sayı yerine `interval_certified: false` — kimsenin ölçmediği bir aralık
basmaktansa.

## Arayüz (Görünüm A)

`web/`, Angular 18, tek bileşen. İstediği tek şey yukarıdaki uçlar: bütün
çağrıları göreceli adreslere gidiyor, yani derlenmiş arayüz API'yi hangi
makinede durursa dursun buluyor ve pakette gömülü bir adres kalmıyor.

Ekranda ne var:

- **İddia sınırı önce geliyor.** K27'nin cümlesi arama kutusunun üstünde,
  API'nin verdiği hâliyle; arayüz kendi metnini yazmıyor, yanıtın taşıdığını
  basıyor. Böylece sınır değişirse arayüzü yeniden derlemek gerekmiyor.
- **Dört sinyal dört ayrı sütun.** Kimyasal yenilik, hedef güvenilirliği, aralık
  ve kanıt sayısı yan yana duruyor; tek bir rozete toplanmıyorlar — yukarıdaki
  gerekçenin arayüz tarafı.
- **İki sıralama ekseni de seçilebiliyor** (`raw_prediction`,
  `target_standardised`); standartlaştırılmış değeri olmayan satırlar sona
  düşüyor, araya karışmıyor.
- **Kanıt paneli satırın altında açılıyor**, en yakın ölçülmüş analoglar
  benzerlik sırasında. Bir satır için bir kez çekiliyor ve satıra ilişiyor.
- **Kalibre edilemeyen kova sayı yerine gerekçe gösteriyor**, API ne diyorsa o.
- **Renk tek başına anlam taşımıyor**: her işaret yanında yazısıyla duruyor.

Serbest metin ilaç adı arayüzde de çözülmüyor: kutu SMILES mi yoksa ChEMBL
molekül kimliği mi girildiğini kendi anlıyor, ikisi de değilse API'nin 422
gerekçesini olduğu gibi gösteriyor.

## Paketleme

```bash
docker compose up        # http://127.0.0.1:8000
```

İki aşamalı imaj: Node arayüzü derliyor, Python 3.12.10 yalnız çalışma zamanını
kuruyor. `requirements-service.txt` on iki paket kuruyor ve torch'u dışarıda
bırakıyor (K69), yani imaj araştırma ortamının bir kopyası değil. Paket
(`data/service/`) imaja girmiyor, salt okunur bağlanıyor: türetilmiş ChEMBL
tabloları CC BY-SA 3.0 altında ve her dağıtımda yeniden üretiliyor.

Ayrıntı ve demonun üç yedeği: `docs/04_demo_yedekleri.md`.

## Testler

`tests/test_service.py`, 27 test, sentetik bir paket üzerinde: 64 bit parmak
izi, üç hedef, gerçek bir RDKit parmak izi ve gerçek bir LightGBM fit'i. Gerçek
paket 29 GB'lık ChEMBL dökümünü ve bir saatlik fit'i istiyor, o yüzden yalnız
ürünü çalıştırınca görülecek değişmezler burada denetleniyor: yükleyicinin
dürüstçe servis edemeyeceği paketi reddetmesi, kalibre edilemeyen kovanın
aralık vermemesi, iki sıralama ekseninin de dönmesi, kanıt panelinin yalnız
ölçülmüş satır tutması.

Son üç test arayüzün sözleşmesini tutuyor: `web/src/app/api.types.ts`'teki
alan adlarını okuyup API'nin gerçekten gönderdikleriyle karşılaştırıyorlar.
Bir uca alan eklenip arayüz tarafı unutulursa test düşüyor — arayüz sessizce
boş bir sütun çizmiyor.

`tests/test_packaging.py`, 10 test, imajla deponun anlaşması gereken yerler:
çalışma zamanı sürümleri `requirements.txt`'tekilerle aynı mı, bağlama yolu
`paths.service` ile aynı mı, ağır yığından bir şey sızmış mı, arayüz API'nin
servis ettiği yola kopyalanıyor mu. İmajı derlemiyor: demoyu bozan şey
başarısız bir derleme değil, sessizce yanlış şeyi servis eden başarılı bir
derleme.
