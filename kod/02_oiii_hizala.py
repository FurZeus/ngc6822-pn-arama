import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from skimage.registration import phase_cross_correlation
U='veri/'
def ld(f):
    h=fits.open(U+f)[1];return h.data.astype(np.float32),WCS(h.header),h.header
D,wD,hD=ld('tu1041797_fits_1.fz');A,wA,hA=ld('tu1042436_fits_1.fz');B,wB,hB=ld('tu1045827_fits_1.fz')
print(D.shape,A.shape,B.shape)
def shift_to(ref_w,img,w):
    dx=int(round(w.wcs.crpix[0]-ref_w.wcs.crpix[0]));dy=int(round(w.wcs.crpix[1]-ref_w.wcs.crpix[1]))
    return dx,dy
ref=wD
out={}
for nm,im,w in [('A',A,wA),('B',B,wB)]:
    dx,dy=shift_to(ref,im,w);print(nm,'wcs shift',dx,dy)
    H,W=D.shape;res=np.full(D.shape,np.nan,np.float32)
    # pixel p in D -> p+d in im
    ys=slice(max(0,-dy),min(H,im.shape[0]-dy));xs=slice(max(0,-dx),min(W,im.shape[1]-dx))
    res[ys,xs]=im[ys.start+dy:ys.stop+dy,xs.start+dx:xs.stop+dx]
    # refine with phase correlation on a central tile
    cy,cx=H//2,W//2;t=slice(cy-1000,cy+1000),slice(cx-1000,cx+1000)
    a=np.nan_to_num(D[t]-np.nanmedian(D[t]));b=np.nan_to_num(res[t]-np.nanmedian(res[t]))
    sh,_,_=phase_cross_correlation(a,b,upsample_factor=10);print(nm,'residual shift (y,x)',sh)
    out[nm]=res
np.save('ara/D.npy',D);np.save('ara/A.npy',out['A']);np.save('ara/B.npy',out['B'])
