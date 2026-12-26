"""Tayfla doğrulanmış PN'lerle sıralama sınaması.

İki yöntem karşılaştırılır:
  1. Lojistik regresyon, her PN sırayla dışarıda bırakılarak.
  2. Beş sabit fiziksel kural, eğitim yok.

Girdi: sonuclar/havuz.csv.gz. Görüntü dosyası gerekmez.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

KOK = Path(__file__).resolve().parent.parent
PN_10 = [4, 5, 7, 10, 11, 12, 13, 20, 23, 24]
PN_14 = sorted(PN_10 + [14, 16, 17, 21])
HUBBLE = ["F475W", "renk", "lsnr", "lf814", "halka_sn", "konsantrasyon", "genislik_arcsn", "komsu"]


def log_kirp(x, bos):
    """log10 alır; 0,3'ün altını kırpar, ölçümü olmayanlara `bos` yazar."""
    return np.where(np.isfinite(x), np.log10(np.clip(x, 0.3, None)), bos)


def sira(puan, pn, i):
    """i. kaynağın, etiketsiz kaynaklar arasındaki sırası (1 en iyi)."""
    return int((puan[~pn] > puan[i]).sum()) + 1


def lojistik(q, sutun, satir, kume, pn):
    x = StandardScaler().fit_transform(q[sutun].fillna(q[sutun].median()).values)
    cikti = []
    for n in kume:
        y = np.zeros(len(q), int)
        y[[satir[k] for k in kume if k != n]] = 1
        egitim = np.ones(len(q), bool)
        egitim[satir[n]] = False
        model = LogisticRegression(C=0.05, class_weight="balanced", max_iter=1000)
        model.fit(x[egitim], y[egitim])
        cikti.append(sira(model.decision_function(x), pn, satir[n]))
    return np.array(cikti)


def kurallar(q):
    return (
        (q.oiii_sn >= 5)          # [O III] fazlalığı en az 5 sigma
        & (q.kontrast >= 1)       # çizgi en az yıldız ışığı kadar parlak
        & q.yer_verisi
        & (q.halka_orani <= 0.2)  # ışık kompakt
        & q.tepe                  # [O III] tepesi kaynağın yaklaşık 1 yay saniyesi içinde
        & (q.ha_sn >= 3)          # H-alfa en az 3 sigma
    ).values


def yaz(ad, r):
    print(f"{ad:42s} medyan {np.median(r):8.1f}   ilk 100: {(r <= 100).sum()}/{len(r)}")


def main():
    q = pd.read_csv(KOK / "sonuclar" / "havuz.csv.gz")
    q["lsnr"] = np.log10(q.snr)
    q["lf814"] = np.sign(q.f814_snr) * np.log10(1 + q.f814_snr.abs())
    q["lo3"] = log_kirp(q.oiii_sn, np.log10(0.3))
    q["lha"] = log_kirp(q.ha_sn, 0.13)
    pn = (q.pn_no > 0).values
    satir = {int(n): i for i, n in q.pn_no[pn].items()}
    gecen = kurallar(q)
    puan = np.where(gecen, 1e6, 0) + q.oiii_sn.values

    for kume in (PN_10, PN_14):
        print(f"\n{len(kume)} PN, {len(q)} kaynak")
        yaz("Lojistik: Hubble", lojistik(q, HUBBLE, satir, kume, pn))
        yaz("Lojistik: Hubble + [O III]", lojistik(q, HUBBLE + ["lo3"], satir, kume, pn))
        yaz("Lojistik: Hubble + [O III] + H-alfa", lojistik(q, HUBBLE + ["lo3", "lha"], satir, kume, pn))
        yaz("Beş sabit kural", np.array([sira(puan, pn, satir[n]) for n in kume]))

    yeni = gecen & (q.bilinen_kayda_uzaklik > 3).values
    print(f"\nKuralları geçen, bilinen kayıtlardan 3 yay saniyesinden uzak kaynak: {yeni.sum()}")


if __name__ == "__main__":
    main()
