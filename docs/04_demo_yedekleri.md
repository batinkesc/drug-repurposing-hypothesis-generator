# Aşama 9 — demo yedekleri

> Savunma günü demo çalışmıyorsa ürün yok.

Ürün tasarımı üç yedeği zorunlu tutuyor. Bu belge üçünün de ne olduğunu, hangi
dosyaların hazır olduğunu ve geriye ne kaldığını yazar.

| # | Yedek | Durum |
| --- | --- | --- |
| 1 | Yerelde `docker compose up` ile açılan sürüm | Hazır: `Dockerfile`, `docker-compose.yml`, `requirements-service.txt` |
| 2 | 3 dakikalık kayıtlı demo videosu | Çekim senaryosu aşağıda; kaydı sen alacaksın |
| 3 | Ekran görüntülü yedek slayt | Çekim listesi aşağıda; görüntüleri sen alacaksın |

Üçü birbirinin yerine geçmiyor, sırayla deneniyor. 1 internet kesilirse,
2 bilgisayar açılmazsa, 3 projeksiyon video oynatmazsa devreye giriyor.

## Yedek 1 — yerel Docker

```bash
# Savunmadan BİR GÜN ÖNCE, interneti olan makinede:
python scripts/14_export_service_artifacts.py   # data/service/ dolar
docker compose build                            # RDKit ve npm paketleri iner

# Savunma günü, internetsiz:
docker compose up
# http://127.0.0.1:8000
```

İmaj iki aşamalı: birinci aşama Node ile arayüzü derliyor, ikinci aşama
Python 3.12.10 üzerine yalnız çalışma zamanı bağımlılıklarını kuruyor. K69
gereği torch imaja hiç girmiyor; `requirements-service.txt` on iki paket
kuruyor, `requirements.txt` ise yirmi beş.

**Paket imajın içinde değil.** `data/service/` salt okunur bağlanıyor, çünkü
türetilmiş ChEMBL tabloları CC BY-SA 3.0 altında ve her dağıtımda yeniden
üretiliyor. Paket yoksa konteyner yine açılıyor ve `/health` `ready: false`
diyor — projeksiyonda okunabilir bir hata, çöken bir süreç değil.

Başka bir makineye internetsiz taşımak gerekirse:

```bash
docker save dti-service:1 | gzip > dti-service.tar.gz
docker load < dti-service.tar.gz
```

`tests/test_packaging.py` imajla deponun anlaşması gereken yerleri tutuyor:
çalışma zamanı sürümleri `requirements.txt`'teki sürümlerle aynı mı, bağlama
yolu `paths.service` ile aynı mı, ağır yığından bir şey sızmış mı. İmajı
derlemiyor — demoyu bozan şey başarısız bir derleme değil, sessizce yanlış şeyi
servis eden başarılı bir derleme.

## Yedek 2 — 3 dakikalık video

Ekran kaydı, sesli anlatımla. Tek çekim, kurgu yok: kurgulanmış bir demo
savunmada "acaba gerçekten çalışıyor mu" sorusunu doğurur.

| Süre | Ekranda | Söylenen |
| --- | --- | --- |
| 0:00–0:20 | Terminal, `docker compose up` | Tek komutla açılıyor, internet gerekmiyor |
| 0:20–0:35 | Açılış ekranı, iddia sınırı paneli | Ürün ne iddia etmiyor: terapötik fayda değil, yönü bilinmeyen bir bağlanma hipotezi (K27) |
| 0:35–1:10 | Bilinen bir ilacın SMILES'i giriliyor, sıralı tablo | Çıktı birimi: hedef listesi, dört sinyaliyle |
| 1:10–1:50 | Dört sinyal sütunu tek tek | Kimyasal yenilik, hedef güvenilirliği, aralık, kanıt sayısı — neden tek rozete toplanmadığı |
| 1:50–2:20 | Bir satırın kanıt paneli açılıyor | Yakın analoglar ölçülmüş değerleriyle; tahmin değil, ölçüm |
| 2:20–2:40 | Yapıda çok yeni bir molekül giriliyor | Kalibre edilemeyen kova sayı yerine gerekçe gösteriyor |
| 2:40–3:00 | Kapsam dipnotu, ChEMBL atfı | Kapsam 565 hedef, 5 aile; veri CC BY-SA 3.0 |

Kayıt alırken: tarayıcıyı tam ekran yap, yakınlaştırmayı %125'e çıkar (uzaktan
okunsun), bildirimleri kapat, aramayı yavaş yaz. Dosyayı depoya koyma, 3
dakikalık kayıt depoyu şişirir; sunum dosyasının yanında ve bir de USB'de dursun.

## Yedek 3 — ekran görüntülü slayt

Video oynamazsa kalan tek şey bu. Beş görüntü yetiyor, hepsi tam ekran ve
kırpılmamış:

1. Açılış ekranı, iddia sınırı paneli görünür hâlde
2. Dolu sonuç tablosu, dört sinyal sütunu okunur hâlde
3. Açılmış kanıt paneli
4. Kalibre edilemeyen kova (gerekçeli satır)
5. `/health` yanıtı veya `docker compose up` çıktısı — çalıştığının kanıtı

Her görüntünün altına bir cümle: ekranda ne olduğu. Slaytta anlatım olmasın,
sen anlatacaksın.

## Teslim paketinde geriye kalanlar

Çalışan uygulama ve depo hazır. Model kartı (`docs/05_model_karti.md`), veri kartı (`docs/06_veri_karti.md`)
ve API belgesi (`docs/07_api.md`) yazıldı. Geriye video kaydı, yedek slayt ve
tez metni kaldı; bu belge yalnız demonun ayakta kalmasını kapsıyor.
