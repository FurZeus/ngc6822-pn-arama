import numpy as np
from scipy.ndimage import gaussian_filter,median_filter,shift,zoom,maximum_filter
D=np.load('ara/D.npy');A=np.load('ara/A.npy');B=np.load('ara/B.npy')
A=shift(np.nan_to_num(A,nan=np.nan),(2.1,0.1),order=1,cval=np.nan)
def prep(X):
    m=np.isfinite(X)&(X!=0)
    Xf=np.where(m,X,np.nan)
    # coarse background
    b=64;H,W=X.shape;h2,w2=H//b,W//b
    blk=np.nanmedian(Xf[:h2*b,:w2*b].reshape(h2,b,w2,b),axis=(1,3))
    blk=np.nan_to_num(blk,nan=np.nanmedian(blk));blk=median_filter(blk,size=5)
    bg=zoom(blk,b,order=1);bgf=np.zeros_like(X);bgf[:h2*b,:w2*b]=bg;bgf[h2*b:]=bgf[h2*b-1];bgf[:,w2*b:]=bgf[:,w2*b-1:w2*b]
    Y=np.where(m,X-bgf,0).astype(np.float32);return Y,m
out={}
for n,X in [('D',D),('A',A),('B',B)]:
    Y,m=prep(X);out[n]=(gaussian_filter(Y,1.5),m);print(n,'done',m.mean())
valid=out['D'][1]&out['A'][1]&out['B'][1];print('common valid',valid.mean())
def robust_sigma(Z,msk):
    v=Z[msk][::50];return 1.4826*np.median(np.abs(v-np.median(v)))
sD=robust_sigma(out['D'][0],valid);sA=robust_sigma(out['A'][0],valid);sB=robust_sigma(out['B'][0],valid)
print('sigma',sD,sA,sB)
# stars: bright D peaks
Ds=out['D'][0];pk=(Ds==maximum_filter(Ds,size=9))&valid&(Ds>20*sD)
ys,xs=np.nonzero(pk);print('bright stars',len(ys))
ks={}
for n in 'AB':
    O=out[n][0];r=O[ys,xs]/Ds[ys,xs];ok=(r>0)&(r<20);ks[n]=np.median(r[ok]);print(n,'k',ks[n],'scatter',1.4826*np.median(np.abs(r[ok]-ks[n])))
# combined O3 weighted
wA=1/sA**2;wB=1/sB**2
O=(out['A'][0]/ks['A']*wA*ks['A']**2+out['B'][0]/ks['B']*wB*ks['B']**2)/(wA*ks['A']**2+wB*ks['B']**2)  # in D51 flux units
sO=1/np.sqrt(wA*ks['A']**2+wB*ks['B']**2)
E=O-Ds  # excess in D51-equivalent units: [OIII] line enhancement over continuum
sE=np.hypot(sO,sD)
print('sO',sO,'sE',sE)
np.save('ara/As.npy',(out['A'][0]/ks['A']).astype(np.float32));np.save('ara/Bs.npy',(out['B'][0]/ks['B']).astype(np.float32));np.save('ara/sAB.npy',np.array([sA/ks['A'],sB/ks['B']]));np.save('ara/E.npy',E.astype(np.float32));np.save('ara/O.npy',O.astype(np.float32));np.save('ara/Ds.npy',Ds);np.save('ara/valid.npy',valid)
np.save('ara/meta.npy',np.array([sD,sO,sE,ks['A'],ks['B']]))
