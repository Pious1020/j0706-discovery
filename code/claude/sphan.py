"""Calibrate SPHEREx aperture fluxes with comparison stars of known photospheric spectrum, then build the spectrum of J0706 in 2025-26."""
import numpy as np,pandas as pd
D=pd.read_csv('sphx_raw.csv');C=pd.read_csv('comps.csv');C['name']=[f'c{i}' for i in range(len(C))]
wl=np.array([1.235,1.662,2.159,3.353,4.603]);zp=np.array([1594,1024,666.7,309.54,171.79])
def sed(r,l):
    f=zp*10**(-.4*np.array([r.J,r.H,r.K,r.W1,r.W2]))*1e3;return np.exp(np.interp(np.log(l),np.log(wl),np.log(f*wl**2)))/l**2     # smooth in lambda^2 F_nu (Rayleigh-Jeans flat)
D=D[np.isfinite(D.f2)&(D.e2>0)];K=C.set_index('name');G=D[D.name!='TARGET'].copy();G['exp']=[sed(K.loc[n],w) if n in K.index else np.nan for n,w in zip(G.name,G.wave)];G=G[(G.wave>1.25)&(G.wave<5.05)]
good=[n for n,q in G.groupby('name') if len(q)>20 and np.nanstd(np.log(np.clip(q.f2/q.exp,.05,20)))<.35];print('usable comparison stars',good);G=G[G.name.isin(good)];G['r']=G.f2/G.exp
off=G.groupby('name').r.median();G['r']/=G.name.map(off)/off.median()
T=D[D.name=='TARGET'].copy();
def cal(l,w=.10):
    q=G[abs(np.log(G.wave/l))<w];return np.median(q.r),1.4826*np.median(abs(q.r-np.median(q.r)))/np.sqrt(len(q)),1.4826*np.median(abs(q.r-np.median(q.r))),len(q)
T=T[(T.wave>1.25)];Z=np.array([cal(l)[:3] for l in T.wave]);T['F']=T.f2/Z[:,0];T['eF']=np.hypot(T.e2/Z[:,0],T.F*Z[:,2]*.7);T.to_csv('target_cal.csv',index=False);print('calibration ratio near 1.6, 2.2, 3.3, 4.6 um:',[tuple(np.round(cal(l),3)) for l in(1.6,2.2,3.3,4.6)])
print('dates',T.mjd.min(),T.mjd.max(),(pd.Timestamp('1858-11-17')+pd.to_timedelta(T.mjd.min(),unit='D')).date(),(pd.Timestamp('1858-11-17')+pd.to_timedelta(T.mjd.max(),unit='D')).date(),len(T))
b=np.r_[1.3,1.5,1.7,1.9,2.15,2.4,2.6,2.8,3.0,3.2,3.4,3.6,3.8,4.0,4.2,4.4,4.6,4.8,5.05];O=[]
for a,c in zip(b[:-1],b[1:]):
    q=T[(T.wave>=a)&(T.wave<c)]
    if len(q)>1:w=1/q.eF**2;m=(q.F*w).sum()/w.sum();O.append((np.average(q.wave,weights=w),m,max(w.sum()**-.5,q.F.std()/np.sqrt(len(q))),len(q)))
O=pd.DataFrame(O,columns='wave F e n'.split())
star=pd.Series(dict(J=13.270,H=12.603,K=12.347,W1=12.282,W2=12.132));O['star']=[sed(star,l) for l in O.wave];O['excess']=O.F-O.star;O.to_csv('spectrum_2025.csv',index=False);print(O.round(2).to_string(index=False))
from scipy.optimize import curve_fit
h,k,c=6.626e-34,1.381e-23,2.998e8;B=lambda l,T,A:A*1e3*(1/l)**3/(np.exp(h*c/(l*1e-6)/k/T)-1);q=O[O.wave>2.3];p,cv=curve_fit(B,q.wave,q.excess,p0=[900,1],sigma=np.hypot(q.e,.03*q.F),absolute_sigma=True);r=(q.excess-B(q.wave,*p))/np.hypot(q.e,.03*q.F);print('blackbody fit to 2.3-5 um excess: T = %.0f +/- %.0f K, chi2 %.1f for %d points'%(p[0],cv[0,0]**.5,(r**2).sum(),len(q)))
pl,cv2=curve_fit(lambda l,a,A:A*(l/3.5)**a,q.wave,q.excess,p0=[1,3],sigma=np.hypot(q.e,.03*q.F),absolute_sigma=True);r2=(q.excess-pl[1]*(q.wave/3.5)**pl[0])/np.hypot(q.e,.03*q.F);print('power law F_nu ~ lambda^%.2f: chi2 %.1f'%(pl[0],(r2**2).sum()))
s=5.67e-8;F=lambda T,A:np.trapezoid(B(np.geomspace(.5,300,4000),T,A)*1e-29*c/(np.geomspace(.5,300,4000)*1e-6)**2,np.geomspace(.5,300,4000)*1e-6);d=1/6.0371e-3*3.0857e16;Ld=4*np.pi*d**2*F(*p)/3.828e26;print('dust luminosity %.4f Lsun = %.3f of the star'%(Ld,Ld/.0207))
# time behaviour within 2025-26 at 3-5 um
T['ex']=T.F-[sed(star,l) for l in T.wave];T['ratio']=T.ex/B(T.wave,*p);u=T[T.wave>3.0];g=(u.mjd.sort_values().diff()>25).cumsum();u=u.assign(g=g.reindex(u.index))
for _,q in u.groupby('g'):print('   ',(pd.Timestamp('1858-11-17')+pd.to_timedelta(q.mjd.mean(),unit='D')).date(),'n',len(q),'excess relative to mean model %.2f +/- %.2f'%(q.ratio.median(),1.4826*np.median(abs(q.ratio-q.ratio.median()))/np.sqrt(len(q))))
