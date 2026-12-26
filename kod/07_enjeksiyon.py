"""Yapay kaynak (enjeksiyon-kurtarma) testi.

6 ziyaretin birer şeridine, o ziyaretin yıldızlarından çıkarılan PSF ile bilinen parlaklıkta yapay kaynak
eklenir ve yöntemin kaçını geri bulduğu ölçülür. Görüntüler MAST'tan okunur.
Çıktı: sonuclar/enjeksiyon_kurtarma_ham.csv, sonuclar/enjeksiyon_kurtarma_magnitud.csv
"""
import importlib
import sys
from pathlib import Path

KOK = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(KOK / "kod"))
G = importlib.import_module("01_hubble_tarama")

import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter, shift as ndshift
from scipy.stats import median_abs_deviation as mad

# Kaynak sayısına göre seyrekten kalabalığa 6 ziyaret
ZIYARET = [f"hst_17833_{k}_acs_wfc_f475w_jfcp{k}" for k in ("98", "74", "69", "cg", "85", "44")]
N = 16  # PSF yarı genişliği, piksel


def get_psf(a,sc,z):
    g=gaussian_filter(a,1.2); pk=(g==maximum_filter(g,size=31))&(g>0); ys,xs=np.nonzero(pk); keep=[]
    s=1.4826*np.median(np.abs(a[a!=0]-np.median(a[a!=0])))
    for y,x in zip(ys,xs):
        if N+2<y<a.shape[0]-N-2 and N+2<x<a.shape[1]-N-2 and g[y,x]>40*s and g[y,x]<4000*s: keep.append((g[y,x],y,x))
    keep=sorted(keep,reverse=True)[:60]; st=[]
    for _,y,x in keep:
        sl=a[y-N:y+N+1,x-N:x+N+1].copy(); 
        if (sl==0).any():continue
        # alt-piksel merkez: ağırlık merkezi
        yy,xx=np.mgrid[-N:N+1,-N:N+1]; w=np.clip(sl-np.median(sl[np.hypot(yy,xx)>12]),0,None); w=w*(np.hypot(yy,xx)<=4)
        cy,cx=(w*yy).sum()/w.sum(),(w*xx).sum()/w.sum(); sl=ndshift(sl-np.median(sl[np.hypot(yy,xx)>12]),(-cy,-cx),order=3)
        # komşuluk ve yan tepe kontrolü
        if (np.abs(sl[np.hypot(yy,xx)>10]).max()>0.03*sl.max()):continue
        st.append(sl/sl.sum())
    if len(st)<5:return None
    P=np.median(st,axis=0); yy,xx=np.mgrid[-N:N+1,-N:N+1]; P[np.hypot(yy,xx)>14]=0; return P/P.sum(),len(st)
def inj_visit(d5,seed,ntr=4,nper=45):
    rg=np.random.default_rng(seed); d8=d5.replace('f475w','f814w'); u5,u8=G.DL+d5+'_drc.fits',G.DL+d8+'_drc.fits'
    h5,o5=G.hdr(u5,0);h5,o5=G.hdr(u5,o5) if h5.get('NAXIS',0)==0 else (h5,o5); h8,o8=G.hdr(u8,0);h8,o8=G.hdr(u8,o8) if h8.get('NAXIS',0)==0 else (h8,o8)
    nx,ny=h5['NAXIS1'],h5['NAXIS2']; sc=abs(h5['CD1_1'])*3600; z=lambda h:-2.5*np.log10(h['PHOTFLAM'])-5*np.log10(h['PHOTPLAM'])-2.408; z5,z8=z(h5),z(h8)
    # veri dolu bantı bul
    for frac in (0.5,0.4,0.6,0.3,0.7):
        y0=int(ny*frac)-200; ya=y0-40; yb=y0+440
        a5=np.frombuffer(G.rng(u5,o5+ya*nx*4,o5+yb*nx*4-1),'>f4').reshape(yb-ya,nx).astype(np.float32)
        if (a5==0).mean()<0.3:break
    a8=np.frombuffer(G.rng(u8,o8+ya*nx*4,o8+yb*nx*4-1),'>f4').reshape(yb-ya,nx).astype(np.float32)
    a5=np.nan_to_num(a5);a8=np.nan_to_num(a8)
    r5=get_psf(a5,sc,z5); r8=get_psf(a8,sc,z8)
    if r5 is None or r8 is None:return d5,None
    P5,n5=r5;P8,n8=r8; yy,xx=np.mgrid[-N:N+1,-N:N+1]; ap_mask=(np.hypot(yy,xx)*sc<=0.2)
    k5=P5[ap_mask].sum(); k8=P8[ap_mask].sum()   # 0,2″ açıklıktaki pay
    g0=gaussian_filter(a5,1.2); v=g0[a5!=0]; s0=1.4826*np.median(np.abs(v-np.median(v))); pk0=(g0==maximum_filter(g0,size=15))&(g0>5*s0)
    yp,xp=np.nonzero(pk0); out=[]
    for t in range(ntr):
        b5=a5.copy();b8=a8.copy();pos=[]
        while len(pos)<nper:
            x=rg.uniform(60,nx-60);y=rg.uniform(60,a5.shape[0]-60)
            if (a5[int(y)-5:int(y)+6,int(x)-5:int(x)+6]==0).any():continue
            if any(np.hypot(x-px,y-py)<60 for px,py,*_ in pos):continue
            m=rg.uniform(21.5,26.8);c=rg.choice([-1.2,-0.3,0.0]); pos.append((x,y,m,c))
        for x,y,m,c in pos:
            for b,P,k,zz,mm in ((b5,P5,k5,z5,m),(b8,P8,k8,z8,m-c)):
                f=10**(-0.4*(mm-zz))/k; ix,iy=int(round(x)),int(round(y)); st=ndshift(P,(y-iy,x-ix),order=3)*f
                b[iy-N:iy+N+1,ix-N:ix+N+1]+=st
        g=gaussian_filter(b5,1.2); vv=g[b5!=0]; s=1.4826*np.median(np.abs(vv-np.median(vv))); mx=(g==maximum_filter(g,size=15))&(g>5*s); ys,xs=np.nonzero(mx)
        for x,y,m,c in pos:
            # yerel kalabalık: enjeksiyondan önceki tepeler 3″ içinde
            crowd=int((np.hypot(xp-x,yp-y)*sc<=3.0).sum())
            d=np.hypot(xs-x,ys-y); j=np.argmin(d) if len(d) else None
            rec=dict(visit=d5,m_in=m,c_in=c,crowd=crowd,det=False,scan=False,pool=False,rank=False,dm=np.nan,snr=np.nan)
            if j is not None and d[j]<=3:
                xx_,yy_=xs[j],ys[j]; f5=G.ap(b5,xx_,yy_,sc); f8=G.ap(b8,xx_,yy_,sc)
                if np.isfinite(f5) and f5>0:
                    bl=[G.ap(b5,xx_+dx,yy_+dy,sc) for dx in (-60,-40,40,60) for dy in (-60,-40,40,60) if 25<xx_+dx<nx-25 and 40<yy_+dy<b5.shape[0]-40]
                    sg=mad(bl,scale='normal',nan_policy='omit') if len(bl)>4 else np.nan
                    b8l=[G.ap(b8,xx_+dx,yy_+dy,sc) for dx in (-60,-40,40,60) for dy in (-60,-40,40,60) if 25<xx_+dx<nx-25 and 40<yy_+dy<b8.shape[0]-40]
                    sg8=mad(b8l,scale='normal',nan_policy='omit') if len(b8l)>4 else np.nan
                    if np.isfinite(sg) and sg>0 and np.isfinite(f8) and np.isfinite(sg8) and sg8>0:
                        m5=z5-2.5*np.log10(f5); m8=z8-2.5*np.log10(f8) if f8/sg8>=3 else z8-2.5*np.log10(3*sg8); C=m5-m8; sn=f5/sg
                        rec.update(det=True,dm=m5-m,snr=sn)
                        ok=sn>=5 and m5<=26.5 and -3<C<0.3 and not (C>=-1 and (m5>25.5 or sn<8)); rec['scan']=bool(ok)
                        rec['pool']=bool(ok and sn>=8 and -2.3<C<0.15 and 20.5<=m5<=25.5); rec['rank']=bool(rec['pool'] and sn>=10 and m5<=24.0)
            out.append(rec)
    return d5,(pd.DataFrame(out),n5,n8)


def main():
    t = time.time()
    tablo = []
    with ThreadPoolExecutor(3) as ex:
        for v, r in ex.map(lambda i: inj_visit(ZIYARET[i], 100 + i), range(len(ZIYARET))):
            print(v, "PSF kurulamadı" if r is None else f"{len(r[0])} yapay kaynak", round(time.time() - t), "s", flush=True)
            if r is not None:
                tablo.append(r[0].assign(visit=v.split("_")[-1]))
    df = pd.concat(tablo, ignore_index=True)
    df.to_csv(KOK / "sonuclar" / "enjeksiyon_kurtarma_ham.csv", index=False)
    df["mbin"] = pd.cut(df.m_in, [21.5, 22.5, 23.5, 24.0, 24.5, 25.0, 25.5, 26.0, 26.8])
    for c in ("det", "scan", "pool", "rank"):
        df[c] = df[c].astype(bool)
    o = df.groupby("mbin", observed=True).agg(n=("det", "size"), det=("det", "mean"), scan=("scan", "mean"),
                                              pool=("pool", "mean"), rank=("rank", "mean"), dm=("dm", "median")).round(3)
    print(o)
    o.to_csv(KOK / "sonuclar" / "enjeksiyon_kurtarma_magnitud.csv")


if __name__ == "__main__":
    main()
