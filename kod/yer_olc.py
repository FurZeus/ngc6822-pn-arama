"""Yer tabanlı [O III] ve H-alfa görüntülerinde konum ölçümü.

Önce 02_oiii_hizala.py ve 03_oiii_fazlalik.py çalıştırılmış olmalı.
"""
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter

KOK = Path(__file__).resolve().parent.parent
ARA, VERI = KOK / "ara", KOK / "veri"
COS = np.cos(np.radians(-14.8))

E = np.load(ARA / "E.npy")            # [O III] eksi süreklilik
D51 = np.load(ARA / "Ds.npy")         # süreklilik
GECERLI = np.load(ARA / "valid.npy")
SIGMA_D = np.load(ARA / "meta.npy")[0]
W_OIII = WCS(fits.open(VERI / "tu1041797_fits_1.fz")[1].header)
_ha = fits.open(VERI / "ngc6822_HA_SUB_dr4.fits")[0]
HA, W_HA = _ha.data.astype("f4"), WCS(_ha.header)
E3 = maximum_filter(E, 3)


def xy(ra, dec):
    """Gökyüzü konumunu yay saniyesi cinsinden düzleme taşır."""
    return np.c_[np.asarray(ra) * COS * 3600, np.asarray(dec) * 3600]


def kaydir(ra, dec, rng, ic=5, dis=12):
    """Her konumu rastgele yönde ic-dis yay saniyesi kaydırır (kontrol konumu)."""
    r = rng.uniform(ic, dis, len(ra)) / 3600
    t = rng.uniform(0, 2 * np.pi, len(ra))
    return ra + r * np.cos(t) / COS, dec + r * np.sin(t)


def _piksel(w, ra, dec):
    x, y = w.all_world2pix(np.asarray(ra), np.asarray(dec), 0)
    return np.round(x).astype(int), np.round(y).astype(int)


def _anlamlilik(goruntu, gecerli, w, ra, dec, yari, en_az):
    """(3x3 en büyük değer - yerel medyan) / yerel MAD sigması."""
    ny, nx = goruntu.shape
    x, y = _piksel(w, ra, dec)
    cikti = np.full(len(x), np.nan)
    for i, (a, b) in enumerate(zip(x, y)):
        if not (yari <= a < nx - yari and yari <= b < ny - yari):
            continue
        if gecerli is not None and not gecerli[b, a]:
            continue
        dilim = np.s_[b - yari:b + yari + 1:2, a - yari:a + yari + 1:2]
        v = goruntu[dilim]
        v = v[gecerli[dilim]] if gecerli is not None else v.ravel()
        if v.size < en_az:
            continue
        m = np.median(v)
        s = 1.4826 * np.median(np.abs(v - m))
        cikti[i] = (goruntu[b - 1:b + 2, a - 1:a + 2].max() - m) / s
    return cikti


def oiii(ra, dec):
    return _anlamlilik(E, GECERLI, W_OIII, ra, dec, 50, 500)


def halfa(ra, dec):
    return _anlamlilik(HA, None, W_HA, ra, dec, 40, 1)


def bicim(ra, dec):
    """Beş kuralın [O III] biçim ölçüleri.

    kontrast   : çizgi / süreklilik
    halka_orani: 1,5-2,5 yay saniyesi halkasının tepeye oranı (küçükse kompakt)
    tepe       : en parlak [O III] pikseli kaynağa yaklaşık 1 yay saniyesinden yakın mı
    """
    ny, nx = E.shape
    x, y = _piksel(W_OIII, ra, dec)
    ok = (x > 60) & (x < nx - 60) & (y > 60) & (y < ny - 60)
    x, y = np.where(ok, x, 100), np.where(ok, y, 100)
    ok &= GECERLI[y, x]
    cizgi = E3[y, x]
    surek = np.max([D51[y + a, x + b] for a in (-1, 0, 1) for b in (-1, 0, 1)], axis=0)
    yy, xx = np.mgrid[-10:11, -10:11]
    r = np.hypot(xx, yy)
    ry, rx = np.where((r >= 6) & (r <= 10))
    halka = np.empty(len(x), np.float32)
    for s in range(0, len(x), 20000):
        d = slice(s, s + 20000)
        halka[d] = np.median(E[y[d][:, None] + ry - 10, x[d][:, None] + rx - 10], axis=1)

    def enb(n):
        return np.max([E[y + a, x + b] for a in range(-n, n + 1) for b in range(-n, n + 1)], axis=0)

    return dict(cizgi=cizgi, yer_verisi=ok, kontrast=cizgi / np.maximum(surek, 3 * SIGMA_D),
                halka_orani=halka / np.maximum(cizgi, 1e-9), tepe=enb(4) >= enb(8))
