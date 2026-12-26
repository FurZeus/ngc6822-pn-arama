"""33 ortak ışıma kaynağının Hubble kesitlerinde parlak komşu testi.

Bir kaynağın 2 yay saniyesi içinde en az 10 kat parlak bir F475W tepesi varsa,
yer görüntüsündeki ışık büyük olasılıkla o komşudan gelir. Kesitler MAST'tan okunur.
Girdi: sonuclar/ortak_isima_33.csv, hubble_ham_liste.csv. Çıktı: sonuclar/ortak_isima_33_komsu.csv
"""
import importlib
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

KOK = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(KOK / "kod"))
G = importlib.import_module("01_hubble_tarama")
COS = np.cos(np.radians(-14.8))


def olc(ziyaret, ra, dec, n=40):
    u = G.DL + ziyaret + "_drc.fits"
    h, o = G.hdr(u, 0)
    if h.get("NAXIS", 0) == 0:
        h, o = G.hdr(u, o)
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    olcek = abs(h["CD1_1"]) * 3600
    x, y = (float(v) for v in WCS(h).all_world2pix(ra, dec, 0))
    y0, y1 = max(0, round(y) - n), min(ny, round(y) + n + 1)
    x0, x1 = max(0, round(x) - n), min(nx, round(x) + n + 1)
    a = np.frombuffer(G.rng(u, o + y0 * nx * 4, o + y1 * nx * 4 - 1), ">f4").reshape(y1 - y0, nx)[:, x0:x1]
    g = gaussian_filter(np.nan_to_num(a.astype(np.float32)), 1.2)
    cx, cy = x - x0, y - y0
    ic = g[max(0, round(cy) - 2):round(cy) + 3, max(0, round(cx) - 2):round(cx) + 3].max()
    yy, xx = np.nonzero((g == maximum_filter(g, size=7)) & (g > 0))
    d = np.hypot(xx - cx, yy - cy) * olcek
    m = (d > 0.25) & (d <= 2.0)
    return g[yy, xx][m].max() / ic if m.any() else 0.0


def main():
    e = pd.read_csv(KOK / "sonuclar" / "ortak_isima_33.csv")
    ham = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else "hubble_ham_liste.csv", usecols=["visit", "ra", "dec"])
    agac = cKDTree(np.c_[ham.ra * COS * 3600, ham.dec * 3600])
    ziyaret = [min(ham.visit.values[agac.query_ball_point([r.ra * COS * 3600, r.dec * 3600], 0.5)]) for r in e.itertuples()]
    with ThreadPoolExecutor(6) as ex:
        e["komsu_orani"] = np.round(list(ex.map(olc, ziyaret, e.ra, e.dec)), 1)
    e["parlak_komsu"] = e.komsu_orani >= 10
    e.index = e.index + 1
    e.to_csv(KOK / "sonuclar" / "ortak_isima_33_komsu.csv", index_label="no")
    print("parlak komşusu olan", int(e.parlak_komsu.sum()), "/", len(e))
    print("kalan numaralar", e.index[~e.parlak_komsu].tolist())


if __name__ == "__main__":
    main()
