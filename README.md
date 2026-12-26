# NGC 6822'de gezegenimsi bulutsu adayı arama

Hubble/ACS görüntüleri ile yer tabanlı [O III] ve Hα görüntülerini birleştirerek NGC 6822 cüce gökadasında gezegenimsi bulutsu (PN) adayı arayan bir çalışma.

**Sonuç: doğrulanmış yeni PN bulunamadı.** Çalışma bir arama yöntemi, bu yöntemin bilinen PN'lerle sınanması ve sınırlarının ölçülmesinden oluşuyor.

![Bilinen PN ve PN? konumları](sekiller/ngc6822_pn_harita.png)

*Turuncu: SIMBAD'da PN. Camgöbeği kesikli: PN?. Mavi çizgi: Hubble kapsamı (yaklaşık).*

## Yöntem

1. **Kaynak bulma:** F475W görüntüsünde Gauss yumuşatma (σ = 1,2 piksel), 15×15 maksimum filtresi, 5σ eşik.
2. **Fotometri:** F475W ve F814W'de 0,2″ açıklık.
3. **Havuz:** AB renk −2,3 ile 0,15 arası, 20,5 ≤ F475W ≤ 25,5, sinyal/gürültü ≥ 8.
4. **Yer tabanlı kanıt:** aynı konumda [O III] ve Hα fazlalığı.
5. **Sıralama:** lojistik regresyon ve ayrıca eğitim gerektirmeyen beş sabit kural.

83 Hubble ziyaretinden 238.011 tespit çıktı. Tekrarlar birleşince 186.653, kesimlerden sonra 154.871 kaynak kaldı. Bunların 151.793'ünde [O III] ölçümü var.

### Beş sabit kural

[O III] fazlalığı ≥ 5σ; çizgi en az yıldız ışığı kadar parlak; ışık kompakt; [O III] tepesi kaynağa yaklaşık 1″ yakın; Hα ≥ 3σ.

## Bilinen PN'lerle sınama

Tayfla doğrulanmış PN'lerin yaklaşık 152 bin kaynak içindeki sırası (küçük sıra daha iyi). Lojistik regresyonda her PN sırayla eğitimin dışında bırakıldı.

| Yöntem | 10 PN, medyan sıra | 10 PN, ilk 100 | 14 PN, medyan sıra | 14 PN, ilk 100 |
|---|---|---|---|---|
| Lojistik: Hubble | 3095 | 0/10 | 2887 | 0/14 |
| Lojistik: Hubble + [O III] | 448,5 | 3/10 | 159,5 | 6/14 |
| Lojistik: Hubble + [O III] + Hα | 157,5 | 5/10 | 63,5 | 8/14 |
| Beş sabit kural | 58 | 8/10 | 58 | 10/14 |

## Yeni aday var mı?

Hayır. Aynı ölçütler, 5–12″ kaydırılmış rastgele konumlarda da benzer sıklıkta sağlanıyor:

| Ölçüt | Gözlenen | Rastgele konumlarda |
|---|---|---|
| Beş sabit kural | 101 | 108 |
| Hα ≥ 5σ ve [O III] ≥ 15σ | 33 | 35 |
| [O III] ≥ 15σ | 262 | 252 |

33 kaynağın 24'ünde, 2″ içinde en az 10 kat parlak bir komşu var. Kalan 9 kaynak için de şans düzeyinin üstünde bir kanıt yok.

## Tamlık

6 ziyarete 1080 yapay kaynak eklendi. Havuza giren oran F475W 24,5'e kadar %90 ve üstü, 24,5–25,0 arasında %74, 25,0–25,5 arasında %45.

![Tamlık](sekiller/enjeksiyon_kurtarma_tamlik.png)

## Sınırlar

- [O III] içeren sıralar iyimser: bilinen PN konumlarının bir kısmı [O III] ya da Hα tepesinden alındı.
- Beş kuralın eşikleri elle seçildi, bağımsız bir PN kümesinde sınanmadı.
- Hα görüntüsü havuzun %46'sını kapsıyor.
- Yapay kaynak testi 83 ziyaretin 6'sında yapıldı.
- 20,5 kadir kesimi en parlak PN'leri dışarıda bırakabilir.
- Rastgele konumlar parlaklığa göre eşleştirilmedi.
- Kozmik ışın testi yok.

## Kod

| Dosya | İş | Gereken |
|---|---|---|
| `kod/01_hubble_tarama.py` | Hubble ziyaretlerinden kaynak listesi | internet (MAST), saatler sürer |
| `kod/02_oiii_hizala.py` | Yer görüntülerini hizalar | ham görüntüler |
| `kod/03_oiii_fazlalik.py` | Süreklilikten arındırılmış [O III] görüntüsü | 02 çıktısı |
| `kod/04_havuz.py` | Tekil kaynaklar, havuz ve yer ölçümleri | 01 ve 03 çıktısı |
| `kod/05_siralama.py` | PN'lerle sıralama sınaması | yalnız `sonuclar/havuz.csv.gz` |
| `kod/06_kontroller.py` | Rastgele konum kontrolleri | 03 ve 04 çıktısı, Hα görüntüsü |
| `kod/07_enjeksiyon.py` | Yapay kaynak testi | internet (MAST) |
| `kod/08_komsu_testi.py` | Parlak komşu testi | 01 ve 06 çıktısı, internet |
| `kod/yer_olc.py` | Ortak ölçüm işlevleri | |

Hızlı deneme (ham görüntü gerekmez):

```bash
pip install -r requirements.txt
python kod/05_siralama.py
```

Baştan üretim için betikleri depo kökünden, numara sırasıyla çalıştırın. Ham görüntüler depoda yok; şu adlarla `veri/` klasörüne konmalı:

| Görüntü | Kaynak | Dosya adı |
|---|---|---|
| D51 (süreklilik) | [NOIRLab tu1041797](https://astroarchive.noirlab.edu/api/retrieve/af497481759933015761d35b67ce03ed/) | `tu1041797_fits_1.fz` |
| [O III] | [NOIRLab tu1042436](https://astroarchive.noirlab.edu/api/retrieve/760ae54dd2e968e42fde4241570b2d32/) | `tu1042436_fits_1.fz` |
| [O III] | [NOIRLab tu1045827](https://astroarchive.noirlab.edu/api/retrieve/35ed2c360ac6e20d0c5dbf49bb8e4d79/) | `tu1045827_fits_1.fz` |
| Hα | [SINGS](https://irsa.ipac.caltech.edu/data/SPITZER/SINGS/galaxies/ngc6822/Ancillary/ngc6822_HA_SUB_dr4.fits) | `ngc6822_HA_SUB_dr4.fits` |

## Kaynaklar

- PN kataloğu: Hernández-Martínez ve Peña 2009, [A&A 495, 447](https://doi.org/10.1051/0004-6361:200810412)
- Tayf: Hernández-Martínez vd. 2009, [A&A 505, 1027](https://doi.org/10.1051/0004-6361/200912476)
- Tayf: Richer ve McCall 2007, [ApJ 658, 328](https://doi.org/10.1086/511410)
- Tayf: García-Rojas vd. 2016, [A&A 586, A59](https://doi.org/10.1051/0004-6361/201527265)
- PN'lerin Hubble renk aralığı: Veyette vd. 2014, [ApJ 792, 121](https://doi.org/10.1088/0004-637X/792/2/121)

Veriler: NASA/ESA Hubble Uzay Teleskobu (MAST, GO-17833 ve GO-12180), NOIRLab Astro Data Archive, SINGS (IRSA), SIMBAD (CDS).

## Hazırlayan

Furkan Yenier
