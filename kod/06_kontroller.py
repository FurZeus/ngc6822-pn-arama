"""Şans kontrolü: aynı ölçütler 5-12 yay saniyesi kaydırılmış rastgele konumlarda kaç kez sağlanıyor?

Çıktı: sonuclar/kontrol_oiii.csv, sonuclar/kontrol_oiii_ha.csv, sonuclar/ortak_isima_33.csv
"""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import yer_olc as yer

SONUC = yer.KOK / "sonuclar"


def main(tekrar=3, kural_tekrar=10):
    q = pd.read_csv(SONUC / "havuz.csv.gz")
    kesim = ((q.bilinen_kayda_uzaklik > 3) & (q.komsu <= 3) & (q.snr >= 10) & (q.F475W <= 24)).values
    b = q[kesim].reset_index(drop=True)
    print("kesim kümesi", len(b), "| H-alfa kapsamında", b.ha_sn.notna().sum())
    rng = np.random.default_rng(42)
    k_o, k_h = [], []
    for _ in range(tekrar):
        ra, dec = yer.kaydir(b.ra.values, b.dec.values, rng)
        k_o.append(yer.oiii(ra, dec))
        k_h.append(yer.halfa(ra, dec))
    k_o, k_h = np.array(k_o), np.array(k_h)

    def beklenen(m):
        return round(float(m.sum()) / tekrar, 1)

    t = pd.DataFrame([(e, int((b.oiii_sn >= e).sum()), beklenen(k_o >= e)) for e in (15, 25, 50, 100, 200, 500)],
                     columns=["oiii_esik", "gozlenen", "beklenen"])
    print(t.to_string(index=False))
    t.to_csv(SONUC / "kontrol_oiii.csv", index=False)

    t = pd.DataFrame([(h, o, int(((b.ha_sn >= h) & (b.oiii_sn >= o)).sum()), beklenen((k_h >= h) & (k_o >= o)))
                      for h, o in ((3, 15), (5, 15), (5, 25), (10, 15), (20, 15))],
                     columns=["ha_esik", "oiii_esik", "gozlenen", "beklenen"])
    print(t.to_string(index=False))
    t.to_csv(SONUC / "kontrol_oiii_ha.csv", index=False)
    s = b[(b.ha_sn >= 5) & (b.oiii_sn >= 15)].sort_values("ha_sn", ascending=False)
    s[["ra", "dec", "F475W", "F814W", "renk", "snr", "komsu", "n_ziyaret", "oiii_sn", "ha_sn"]].round(
        {"oiii_sn": 1, "ha_sn": 1, "F475W": 2, "F814W": 2, "renk": 2}).to_csv(SONUC / "ortak_isima_33.csv", index=False)

    # Beş sabit kural, bütün havuz
    p = pd.read_csv(yer.VERI / "pn_katalogu.csv")
    agac = cKDTree(yer.xy(p.RA_deg, p.Dec_deg))
    a = q[(q.bilinen_kayda_uzaklik > 3) & q.ha_sn.notna()]
    sayi = []
    for _ in range(kural_tekrar):
        ra, dec = yer.kaydir(a.ra.values, a.dec.values, rng)
        f = yer.bicim(ra, dec)
        on = f["yer_verisi"] & (f["kontrast"] >= 1) & (f["halka_orani"] <= 0.2) & f["tepe"]
        on &= agac.query(yer.xy(ra, dec))[0] > 3
        i = np.flatnonzero(on)
        sayi.append(int(((yer.oiii(ra[i], dec[i]) >= 5) & (yer.halfa(ra[i], dec[i]) >= 3)).sum()))
    print("beş kural, rastgele konumlar:", sayi, "ortalama", np.mean(sayi))


if __name__ == "__main__":
    main()
