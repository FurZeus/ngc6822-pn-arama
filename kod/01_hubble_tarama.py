"""NGC 6822: Hubble ACS/WFC F475W + F814W ziyaretlerinde nokta kaynak taraması.

Her ziyaret MAST'tan parça parça okunur. F475W görüntüsünde Gauss yumuşatma, yerel maksimum
filtresi ve 5 sigma eşik ile kaynak bulunur; iki bantta 0,2" açıklık fotometrisi yapılır.
Komşu sayısı yazılır, eleme için kullanılmaz. Çıktı bir kaynak listesidir, doğrulanmış PN listesi değildir.
Kozmik ışın testi içermez: tek ziyarette görülen kaynaklara dikkat edin.
"""
import csv,numpy as np,requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.stats import median_abs_deviation as mad
DL='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'
CMIN,CMAX,MMAX,SNR=-3.0,0.3,26.5,5.0   # renk penceresi geniş (−3 … 0,3); sönük sınır, S/N
KIRMIZI_MMAX,KIRMIZI_SNR=25.5,8.0       # renk ≥ −1 olan (daha kırmızı) kaynaklar için daha sıkı: liste boyutunu sınırlar
KEYS=['visit','ra','dec','F475W','F814W','F814W_tespit','renk','snr','f814_snr','halka_sn','konsantrasyon','genislik_arcsn','komsu_3arcsn']
def rng(u,a,b,deneme=8):
    import time
    for k in range(deneme):
        try:
            r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=300)
            if r.status_code in (200,206):return r.content
        except Exception:pass
        time.sleep(min(5*(k+1),40))
    raise RuntimeError('MAST indirme basarisiz')
def hdr(u,off):
    buf=b'';o=off
    while True:
        buf+=rng(u,o,o+28800-1);o+=28800
        for p in range(0,len(buf),80):
            if buf[p:p+8]==b'END     ':return fits.Header.fromstring(buf[:p+80].decode('ascii','ignore')),off+((p+80+2879)//2880)*2880
VISIT_LISTESI=["hst_12180_01_acs_wfc_f475w_jbin01", "hst_12180_02_acs_wfc_f475w_jbin02", "hst_12180_a1_acs_wfc_f475w_jbina1", "hst_12180_a2_acs_wfc_f475w_jbina2", "hst_12180_b1_acs_wfc_f475w_jbinb1", "hst_12180_b2_acs_wfc_f475w_jbinb2", "hst_17833_26_acs_wfc_f475w_jfcp26", "hst_17833_27_acs_wfc_f475w_jfcp27", "hst_17833_28_acs_wfc_f475w_jfcp28", "hst_17833_29_acs_wfc_f475w_jfcp29", "hst_17833_30_acs_wfc_f475w_jfcp30", "hst_17833_31_acs_wfc_f475w_jfcp31", "hst_17833_32_acs_wfc_f475w_jfcp32", "hst_17833_33_acs_wfc_f475w_jfcp33", "hst_17833_34_acs_wfc_f475w_jfcp34", "hst_17833_35_acs_wfc_f475w_jfcp35", "hst_17833_36_acs_wfc_f475w_jfcp36", "hst_17833_37_acs_wfc_f475w_jfcp37", "hst_17833_39_acs_wfc_f475w_jfcp39", "hst_17833_41_acs_wfc_f475w_jfcp41", "hst_17833_43_acs_wfc_f475w_jfcp43", "hst_17833_44_acs_wfc_f475w_jfcp44", "hst_17833_45_acs_wfc_f475w_jfcp45", "hst_17833_47_acs_wfc_f475w_jfcp47", "hst_17833_49_acs_wfc_f475w_jfcp49", "hst_17833_50_acs_wfc_f475w_jfcp50", "hst_17833_51_acs_wfc_f475w_jfcp51", "hst_17833_52_acs_wfc_f475w_jfcp52", "hst_17833_53_acs_wfc_f475w_jfcp53", "hst_17833_54_acs_wfc_f475w_jfcp54", "hst_17833_55_acs_wfc_f475w_jfcp55", "hst_17833_56_acs_wfc_f475w_jfcp56", "hst_17833_57_acs_wfc_f475w_jfcp57", "hst_17833_58_acs_wfc_f475w_jfcp58", "hst_17833_59_acs_wfc_f475w_jfcp59", "hst_17833_60_acs_wfc_f475w_jfcp60", "hst_17833_61_acs_wfc_f475w_jfcp61", "hst_17833_62_acs_wfc_f475w_jfcp62", "hst_17833_63_acs_wfc_f475w_jfcp63", "hst_17833_64_acs_wfc_f475w_jfcp64", "hst_17833_65_acs_wfc_f475w_jfcp65", "hst_17833_66_acs_wfc_f475w_jfcp66", "hst_17833_67_acs_wfc_f475w_jfcp67", "hst_17833_68_acs_wfc_f475w_jfcp68", "hst_17833_69_acs_wfc_f475w_jfcp69", "hst_17833_70_acs_wfc_f475w_jfcp70", "hst_17833_72_acs_wfc_f475w_jfcp72", "hst_17833_73_acs_wfc_f475w_jfcp73", "hst_17833_74_acs_wfc_f475w_jfcp74", "hst_17833_75_acs_wfc_f475w_jfcp75", "hst_17833_76_acs_wfc_f475w_jfcp76", "hst_17833_77_acs_wfc_f475w_jfcp77", "hst_17833_78_acs_wfc_f475w_jfcp78", "hst_17833_79_acs_wfc_f475w_jfcp79", "hst_17833_80_acs_wfc_f475w_jfcp80", "hst_17833_81_acs_wfc_f475w_jfcp81", "hst_17833_82_acs_wfc_f475w_jfcp82", "hst_17833_83_acs_wfc_f475w_jfcp83", "hst_17833_84_acs_wfc_f475w_jfcp84", "hst_17833_85_acs_wfc_f475w_jfcp85", "hst_17833_87_acs_wfc_f475w_jfcp87", "hst_17833_88_acs_wfc_f475w_jfcp88", "hst_17833_89_acs_wfc_f475w_jfcp89", "hst_17833_90_acs_wfc_f475w_jfcp90", "hst_17833_91_acs_wfc_f475w_jfcp91", "hst_17833_92_acs_wfc_f475w_jfcp92", "hst_17833_93_acs_wfc_f475w_jfcp93", "hst_17833_94_acs_wfc_f475w_jfcp94", "hst_17833_95_acs_wfc_f475w_jfcp95", "hst_17833_96_acs_wfc_f475w_jfcp96", "hst_17833_97_acs_wfc_f475w_jfcp97", "hst_17833_98_acs_wfc_f475w_jfcp98", "hst_17833_99_acs_wfc_f475w_jfcp99", "hst_17833_bs_acs_wfc_f475w_jfcpbs", "hst_17833_bt_acs_wfc_f475w_jfcpbt", "hst_17833_bu_acs_wfc_f475w_jfcpbu", "hst_17833_bv_acs_wfc_f475w_jfcpbv", "hst_17833_bw_acs_wfc_f475w_jfcpbw", "hst_17833_bx_acs_wfc_f475w_jfcpbx", "hst_17833_c6_acs_wfc_f475w_jfcpc6", "hst_17833_cg_acs_wfc_f475w_jfcpcg", "hst_17833_cn_acs_wfc_f475w_jfcpcn", "hst_17833_co_acs_wfc_f475w_jfcpco"]
def visits():
    return VISIT_LISTESI   # 83 ziyaret
def ap(a,x,y,sc,rad=.2,r1=.45,r2=.75,n=18):
    ix,iy=int(round(x)),int(round(y));sl=a[iy-n:iy+n+1,ix-n:ix+n+1]
    if sl.shape!=(2*n+1,2*n+1):return np.nan
    yy,xx=np.mgrid[-n:n+1,-n:n+1];rr=np.hypot(xx+ix-x,yy+iy-y)*sc;ok=np.isfinite(sl)&(sl!=0)
    ins=rr<=rad;ring=(rr>=r1)&(rr<=r2)
    if not ok[ins].all() or ok[ring].mean()<.8:return np.nan
    return np.sum(sl[ins]-np.median(sl[ring&ok]))
def ozellik(a,x,y,sc,sg,f,n=18):
    """Sıralama için ek özellikler: halka_sn = 0,45-0,75" halkanın seviyesi/gürültü (parlak yıldız halesine yakınlık),
    konsantrasyon = tepe pikseli / açıklık akısı, genislik = 0,35" içinde akı ağırlıklı yarıçap (nokta kaynak ≈ küçük)."""
    ix,iy=int(round(x)),int(round(y));sl=a[iy-n:iy+n+1,ix-n:ix+n+1]
    yy,xx=np.mgrid[-n:n+1,-n:n+1];rr=np.hypot(xx+ix-x,yy+iy-y)*sc;ok=np.isfinite(sl)&(sl!=0)
    ring=(rr>=.45)&(rr<=.75)&ok
    if ring.sum()<10:return (np.nan,np.nan,np.nan)
    bg=np.median(sl[ring]);sub=np.where(ok,sl-bg,0)
    pk=sub[rr<=.15].max() if (rr<=.15).any() else np.nan
    w=np.clip(sub[rr<=.35],0,None);gen=np.sqrt((w*rr[rr<=.35]**2).sum()/w.sum()) if w.sum()>0 else np.nan
    return (round(float(bg/sg),2),round(float(pk/f),3),round(float(gen),3))
def scan(d5,rows=None,band=400,yaralik=None):
    d8=d5.replace('f475w','f814w');u5,u8=DL+d5+'_drc.fits',DL+d8+'_drc.fits'
    h5,o5=hdr(u5,0);h5,o5=hdr(u5,o5) if h5.get('NAXIS',0)==0 else (h5,o5)
    h8,o8=hdr(u8,0);h8,o8=hdr(u8,o8) if h8.get('NAXIS',0)==0 else (h8,o8)
    nx,ny=h5['NAXIS1'],h5['NAXIS2'];w5,w8=WCS(h5),WCS(h8);sc=abs(h5['CD1_1'])*3600 if 'CD1_1' in h5 else 0.05
    z=lambda h:-2.5*np.log10(h['PHOTFLAM'])-5*np.log10(h['PHOTPLAM'])-2.408;z5,z8=z(h5),z(h8);out=[]
    y0s=range(*yaralik,band) if yaralik else range(0,ny if rows is None else min(rows,ny),band)
    for y0 in y0s:
        y1=min(y0+band+40,ny);pad=40;ya=max(0,y0-pad)
        a5=np.frombuffer(rng(u5,o5+ya*nx*4,o5+y1*nx*4-1),'>f4').reshape(y1-ya,nx).astype(np.float32)
        if not np.isfinite(a5).any() or (a5==0).mean()>.7:continue
        # F814W aynı gökyüzü bölgesi için aynı satırlar (aynı ızgara varsayımı; değilse atla)
        if (h8['NAXIS1'],h8['NAXIS2'])!=(nx,ny):continue
        a8=np.frombuffer(rng(u8,o8+ya*nx*4,o8+y1*nx*4-1),'>f4').reshape(y1-ya,nx).astype(np.float32)
        g=gaussian_filter(np.nan_to_num(a5),1.2);v=g[np.isfinite(a5)&(a5!=0)]
        if v.size<1000:continue
        s=1.4826*np.median(np.abs(v-np.median(v)));mx=(g==maximum_filter(g,size=15))&(g>5*s)   # 15 piksel (0,75") içinde tek tepe
        ys,xs=np.nonzero(mx)
        for x,y in zip(xs,ys):
            if y<pad or y>=a5.shape[0]-pad or x<25 or x>=nx-25 or y+ya<y0 or y+ya>=y0+band:continue
            f5=ap(a5,x,y,sc);f8=ap(a8,x,y,sc)
            if not np.isfinite(f5) or f5<=0:continue
            # gürültü: yakındaki boş açıklıklar
            yy0,xx0=int(y),int(x);bl=[ap(a5,xx0+dx,yy0+dy,sc) for dx in (-60,-40,40,60) for dy in (-60,-40,40,60) if 25<xx0+dx<nx-25 and pad<yy0+dy<a5.shape[0]-pad]
            sg=mad(bl,scale='normal',nan_policy='omit') if len(bl)>4 else np.nan
            if not np.isfinite(sg) or sg<=0 or f5/sg<SNR:continue
            b8=[ap(a8,xx0+dx,yy0+dy,sc) for dx in (-60,-40,40,60) for dy in (-60,-40,40,60) if 25<xx0+dx<nx-25 and pad<yy0+dy<a8.shape[0]-pad]
            sg8=mad(b8,scale='normal',nan_policy='omit') if len(b8)>4 else np.nan
            if not np.isfinite(f8) or not np.isfinite(sg8) or sg8<=0:continue
            m5=z5-2.5*np.log10(f5);det8=f8/sg8>=3
            m8=z8-2.5*np.log10(f8) if det8 else z8-2.5*np.log10(3*sg8)   # F814W yoksa 3σ sınırı
            C=m5-m8
            if m5>MMAX:continue
            if not (CMIN<C<CMAX):continue   # F814W yoksa C bir üst sınırdır, kesme yine uygulanır
            if C>=-1.0 and (m5>KIRMIZI_MMAX or f5/sg<KIRMIZI_SNR):continue   # kırmızıya kayan aralık: yalnız parlak, yüksek S/N
            ra,de=w5.all_pix2world([[x,y+ya]],0)[0]
            out.append(dict(visit=d5,ra=float(ra),dec=float(de),F475W=round(m5,2),F814W=round(m8,2),F814W_tespit='evet' if det8 else 'hayir (3sigma siniri)',renk=round(C,2),snr=round(f5/sg,1),f814_snr=round(float(f8/sg8),1),**dict(zip(('halka_sn','konsantrasyon','genislik_arcsn'),ozellik(a5,x,y,sc,sg,f5)))))
    return out
def komsu_say(liste,yaricap=3.0):
    """Her kaynağa, yaricap (yay saniyesi) içindeki komşu sayısını yazar. Eleme yapmaz."""
    from astropy.coordinates import SkyCoord;import astropy.units as u
    if not liste:return liste
    c=SkyCoord([x['ra'] for x in liste]*u.deg,[x['dec'] for x in liste]*u.deg)
    i,j,d,_=c.search_around_sky(c,yaricap*u.arcsec);n=np.bincount(i,minlength=len(liste))-1
    for x,k in zip(liste,n):x['komsu_3arcsn']=int(k)
    return liste

# ---------------------------------------------------------------------------
# ÇALIŞTIRMA (paralel). Kullanım:
#   pip install astropy scipy requests numpy
#   python kod/01_hubble_tarama.py --test          # 1 ziyaret, süre ölçer
#   python kod/01_hubble_tarama.py                 # bütün ziyaretler (kaldığı yerden devam eder)
#   python kod/01_hubble_tarama.py --is 4          # süreç sayısı
# Her ziyaret cikti/<ziyaret>.csv yazar. Ctrl+C ile durdurup yeniden çalıştırabilirsin.
# ---------------------------------------------------------------------------
def _isle(v,cikti):
    import os,time
    f=os.path.join(cikti,v+'.csv')
    if os.path.exists(f):return v,-1,0.0
    t0=time.time()
    try:r=komsu_say(scan(v))
    except Exception as e:return v,'HATA '+repr(e)[:100],time.time()-t0
    keys=KEYS
    with open(f+'.tmp','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=keys);w.writeheader();w.writerows(r)
    os.replace(f+'.tmp',f)
    return v,len(r),time.time()-t0
def ozet(cikti):
    import os
    keys=KEYS
    tum=[]
    for fn in sorted(os.listdir(cikti)):
        if fn.endswith('.csv'):tum+=list(csv.DictReader(open(os.path.join(cikti,fn))))
    with open('hubble_ham_liste.csv','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=keys);w.writeheader();w.writerows(tum)
    print('toplam kaynak',len(tum),'-> hubble_ham_liste.csv',flush=True)
def yerel():
    import os,time,argparse,concurrent.futures as cf
    ap_=argparse.ArgumentParser();ap_.add_argument('--is',dest='n',type=int,default=max(1,(os.cpu_count() or 2)-1))
    ap_.add_argument('--test',action='store_true');ap_.add_argument('--cikti',default='cikti');a=ap_.parse_args()
    os.makedirs(a.cikti,exist_ok=True);vs=sorted(visits(),key=lambda v:(not v.startswith('hst_17833'),v))
    if a.test:vs=vs[:1]
    bit=[v for v in vs if os.path.exists(os.path.join(a.cikti,v+'.csv'))];kalan=[v for v in vs if v not in bit]
    print(f'{len(vs)} ziyaret, {len(bit)} zaten bitmiş, {len(kalan)} kalan, {a.n} süreç',flush=True)
    t00=time.time();k=0
    with cf.ProcessPoolExecutor(a.n) as ex:
        for fu in cf.as_completed([ex.submit(_isle,v,a.cikti) for v in kalan]):
            v,n,dt=fu.result();k+=1;gecen=(time.time()-t00)/60;eta=gecen/k*(len(kalan)-k)
            print(f'{k}/{len(kalan)} {v} kaynak={n} sure={dt:.0f}s | geçen {gecen:.1f}dk, tahmini kalan {eta:.1f}dk',flush=True)
    ozet(a.cikti)
if __name__=='__main__':
    yerel()
