"""Ham Hubble listesini tekil kaynaklara indirir, havuzu kurar ve yer ölçümlerini ekler.

Girdi: hubble_ham_liste.csv (01_hubble_tarama.py çıktısı).
Çıktı: sonuclar/hubble_kaynaklari.csv.gz, sonuclar/havuz.csv.gz
"""
import sys

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import yer_olc as yer

SONUC = yer.KOK / "sonuclar"
ESLESME = 1.5      # bilinen PN ile kaynak eşleştirme yarıçapı, yay saniyesi
DOGRULANMIS = [4, 5, 7, 10, 11, 12, 13, 14, 16, 17, 18, 19, 20, 21, 23, 24]   # tayfla doğrulanmış, Hubble alanında


def birlestir(t, yaricap=0.4):
    """Farklı ziyaretlerde yaricap içinde kalan tespitleri tek kaynak sayar."""
    cift = cKDTree(yer.xy(t.ra, t.dec)).query_pairs(yaricap, output_type="ndarray")
    n = len(t)
    g = coo_matrix((np.ones(len(cift)), (cift[:, 0], cift[:, 1])), shape=(n, n))
    t = t.assign(grup=connected_components(g, directed=False)[1])
    return t.groupby("grup").agg(
        ra=("ra", "mean"), dec=("dec", "mean"), F475W=("F475W", "median"), F814W=("F814W", "median"),
        renk=("renk", "median"), snr=("snr", "max"), f814_snr=("f814_snr", "max"),
        halka_sn=("halka_sn", "median"), konsantrasyon=("konsantrasyon", "median"),
        genislik_arcsn=("genislik_arcsn", "median"), komsu=("komsu_3arcsn", "median"),
        n_ziyaret=("visit", "nunique")).reset_index(drop=True)


def main():
    ham = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else "hubble_ham_liste.csv")
    u = birlestir(ham)
    print("ham tespit", len(ham), "| tekil kaynak", len(u), "| en az 2 ziyarette", (u.n_ziyaret >= 2).sum())
    u.round({"ra": 6, "dec": 6}).to_csv(SONUC / "hubble_kaynaklari.csv.gz", index=False, float_format="%.8g")

    q = u[(u.renk > -2.3) & (u.renk < 0.15) & u.F475W.between(20.5, 25.5) & (u.snr >= 8)].reset_index(drop=True)
    print("havuz", len(q))
    q["oiii_sn"] = yer.oiii(q.ra, q.dec)
    q = q[np.isfinite(q.oiii_sn)].reset_index(drop=True)
    print("[O III] ölçümü olan", len(q))
    q["ha_sn"] = yer.halfa(q.ra, q.dec)
    b = yer.bicim(q.ra, q.dec)
    for k in ("cizgi", "kontrast", "halka_orani", "tepe", "yer_verisi"):
        q[k] = b[k]
    q["halka_orani"] = q.halka_orani.clip(-1e3, 1e3)

    p = pd.read_csv(yer.VERI / "pn_konumlari.csv", encoding="utf-8-sig")
    agac = cKDTree(yer.xy(q.ra, q.dec))
    q["pn_no"] = 0
    for r in p[p.harita_no.isin(DOGRULANMIS)].itertuples():
        d, i = agac.query(yer.xy([r.kullanilan_ra], [r.kullanilan_dec])[0])
        if d <= ESLESME:
            q.loc[i, "pn_no"] = r.harita_no
        print(f"PN {r.harita_no}: en yakın kaynak {d:.2f}", "" if d <= ESLESME else "(eşleşme yok)")
    kat = pd.read_csv(yer.VERI / "pn_katalogu.csv")
    q["bilinen_kayda_uzaklik"] = np.minimum(
        cKDTree(yer.xy(p.kullanilan_ra, p.kullanilan_dec)).query(yer.xy(q.ra, q.dec))[0],
        cKDTree(yer.xy(kat.RA_deg, kat.Dec_deg)).query(yer.xy(q.ra, q.dec))[0]).round(2)
    q.round({"ra": 6, "dec": 6}).to_csv(SONUC / "havuz.csv.gz", index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
