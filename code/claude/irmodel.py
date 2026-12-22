"""Visit-averaged W1/W2, excess fluxes, blackbody temperature and luminosity of the new dust around J0706-5057."""
import numpy as np,pandas as pd
from scipy.optimize import brentq,minimize
D=pd.read_csv('../data/cand/J070648_neowise.csv');D=D[(D.qual_frame>0)&(D.w1rchi2<5)&(D.w2rchi2<5)&(D.saa_sep>-5)&(D.dist<3)] if 'dist' in D else D
D=D.sort_values('mjd');g=(D.mjd.diff()>30).cumsum();R=[]
for _,q in D.groupby(g):
    def av(m,s):
        x=q[m].dropna();x=x[abs(x-x.median())<4*max(1.4826*np.median(abs(x-x.median())),.02)];return x.mean(),max(x.std()/np.sqrt(len(x)),.004),x.std(),len(x)
    a,b=av('w1mpro','w1sigmpro'),av('w2mpro','w2sigmpro');R.append((q.mjd.mean(),a[0],a[1],a[2],b[0],b[1],b[2],b[3]))
V=pd.DataFrame(R,columns='mjd W1 e1 s1 W2 e2 s2 n'.split());V['date']=(pd.Timestamp('1858-11-17')+pd.to_timedelta(V.mjd,unit='D')).dt.strftime('%Y-%m-%d')
pre=V[(V.mjd<58500)&(V.mjd>56600)];p1,p2=pre.W1.mean(),pre.W2.mean();s1,s2=pre.W1.std(),pre.W2.std();print('baseline 2014-2018: W1 %.3f (scatter %.3f) W2 %.3f (%.3f), %d visits'%(p1,s1,p2,s2,len(pre)))
F1,F2=309.54,171.79;f=lambda z,m:z*10**(-.4*m)*1e3;V['x1']=f(F1,V.W1)-f(F1,p1);V['x2']=f(F2,V.W2)-f(F2,p2);V['ex1']=np.hypot(V.e1,s1/np.sqrt(len(pre)))*.921*f(F1,V.W1);V['ex2']=np.hypot(V.e2,s2/np.sqrt(len(pre)))*.921*f(F2,V.W2)
h,k,c=6.626e-34,1.381e-23,2.998e8;B=lambda l,T:2*h*(c/l)**3/c**2/(np.exp(h*c/l/k/T)-1);l1,l2=3.353e-6,4.603e-6;d=1/6.0371e-3*3.0857e16;Ls=3.828e26
# colour corrections of WISE for a ~1000 K blackbody are ~2% and ignored
def bb(x1,x2):
    try:T=brentq(lambda T:B(l1,T)/B(l2,T)-x1/x2,250,5000)
    except Exception:return np.nan,np.nan,np.nan
    om=x2*1e-29/B(l2,T);R=np.sqrt(om/np.pi)*d;return T,4*np.pi*R**2*5.67e-8*T**4/Ls,R/1.496e11
rng=np.random.default_rng(0);O=[]
for r in V.itertuples():
    if r.x2<4*r.ex2 or r.x1<3*r.ex1:O.append((np.nan,)*4);continue
    t,L,Rb=bb(r.x1,r.x2);S=np.array([bb(max(r.x1+rng.normal()*r.ex1,1e-3),r.x2+rng.normal()*r.ex2)[:2] for _ in range(200)]);O.append((t,np.nanstd(S[:,0]),L,np.nanstd(S[:,1])))
V[['T','eT','L','eL']]=O;pd.set_option('display.width',220);print(V[['date','n','W1','s1','W2','s2','x1','x2','T','eT','L','eL']].round(4).to_string(index=False));V.to_csv('ir_visits.csv',index=False)
# star: bolometric luminosity from 2MASS + Gaia (Mann et al. 2015 K-band relation, BC_K at BP-RP=2.58 about 2.70)
MK=12.347-5*np.log10(1/6.0371e-3)+5;BCK=2.70;Lst=10**(-.4*(MK+BCK-4.74));print('star: M_K %.2f, L = %.4f Lsun'%(MK,Lst));print('peak dust L/L* = %.3f'%(V.L.max()/Lst),'; latest %.3f'%(V.L.dropna().iloc[-1]/Lst))
T=1100;print('blackbody-grain distance for %d K: %.4f au; orbital period there %.1f d (M=0.35)'%(T,np.sqrt(Lst)*(278/T)**2,365.25*np.sqrt((np.sqrt(Lst)*(278/T)**2)**3/.35)))
