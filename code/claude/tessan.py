import numpy as np,pandas as pd,glob,warnings
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
warnings.simplefilter('ignore');RA,DE=106.70010,-50.96390
def lc(f,rap=1.6,npc=6):
    h=fits.open(f);d=h[1].data;w=WCS(h[2].header);x,y=[float(v) for v in w.all_world2pix(RA,DE,0)];t=d['TIME'].astype(float);F=d['FLUX'].astype(float);q=d['QUALITY'];ok=np.isfinite(t)&(q==0)&np.isfinite(F).all((1,2))&(F.sum((1,2))!=0);t,F=t[ok],F[ok];yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];r=np.hypot(xx-x,yy-y);med=np.median(F,0)
    bgm=(r>3)&(med<np.percentile(med,45));A=np.column_stack([np.ones(bgm.sum()),xx[bgm]-7,yy[bgm]-7]);c=np.linalg.lstsq(A,F[:,bgm].T,rcond=None)[0];B=(c[0][:,None,None]+c[1][:,None,None]*(xx-7)+c[2][:,None,None]*(yy-7));G=F-B
    W=np.clip(rap-r+.5,0,1);s=(G*W).sum((1,2));out=G[:,(r>rap+1.2)];lev=c[0]
    good=np.abs(lev-np.median(lev))<6*1.4826*np.median(abs(lev-np.median(lev)))+30;t,s,out,lev=t[good],s[good],out[good],lev[good]
    o=out-out.mean(0);o/=np.maximum(o.std(0),1e-6);U,S_,V=np.linalg.svd(o,full_matrices=False);M=np.column_stack([np.ones(len(t)),U[:,:npc],(lev-lev.mean())/lev.std(),(t-t.mean())]);m=np.ones(len(t),bool)
    for _ in range(5):
        k=np.linalg.lstsq(M[m],s[m],rcond=None)[0];res=s-M@k;sd=1.4826*np.median(abs(res[m]));m=abs(res)<4*sd
    return t,res,np.median(s),sd,(x,y),np.median(np.diff(t))
if __name__=='__main__':
    # expected star flux for Tmag ~ 14.75: zero point 20.44
    f0=10**(-.4*(14.75-20.44));L={}
    for f in sorted(glob.glob('tess/s*.fits')):
        s=int(f[-8:-5]);t,r,md,sd,xy,dt=lc(f);L[s]=(t,r/f0);b=pd.DataFrame(dict(b=np.floor(t*12),r=r/f0)).groupby('b').r.agg(['median','size']);b=b[b['size']>=3];P=1/np.linspace(1/14,1/.15,20000);y=r/f0;m=abs(y)<5*sd/f0;ls=LombScargle(t[m],y[m]).power(1/P,normalization='psd')/np.var(y[m]);i=ls.argmax();ph=2*np.pi*t[m]/P[i];c=np.linalg.lstsq(np.column_stack([np.cos(ph),np.sin(ph),np.ones(m.sum())]),y[m],rcond=None)[0];o=[];z=ls.copy()
        for _ in range(4):j=z.argmax();o.append((round(P[j],3),round(z[j]*1.,1)));z[abs(1/P-1/P[j])<.05]=0
        print(f'S{s:02d} n={len(t)} cadence {dt*1440:.1f} min, 2-h scatter {1.4826*np.median(abs(b["median"]-b["median"].median()))*100:.2f}% | periods {o} | amp {np.hypot(c[0],c[1])*100:.2f}% | lowest 2-h bin {b["median"].min()*100:.1f}%, highest {b["median"].max()*100:.1f}%')
    import pickle;pickle.dump(L,open('tess_lc.pkl','wb'))
    for lab,ss in (('BEFORE 6-8',(6,7,8)),('33-35',(33,34,35)),('61-62',(61,62)),('87-89',(87,88,89))):
        t=np.concatenate([L[s][0] for s in ss]);y=np.concatenate([L[s][1] for s in ss]);sd=1.4826*np.median(abs(y));m=abs(y)<5*sd;P=1/np.linspace(1/14,1/.15,60000);z=LombScargle(t[m],y[m]).power(1/P,normalization='psd')/np.var(y[m]);o=[]
        for _ in range(5):j=z.argmax();o.append((round(P[j],4),round(float(z[j]),1)));z[abs(1/P-1/P[j])<.04]=0
        print(lab,'joint best periods',o)
