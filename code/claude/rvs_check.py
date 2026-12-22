"""Independent check of the Ca II triplet change: raw epoch spectra, no per-spectrum normalisation, three lines stacked in velocity, nulls from other velocities and other dates."""
import glob,numpy as np,pandas as pd
g=pd.read_csv('out/gaia_epoch_clean.csv');T=dict(zip(g.transit_id.astype('int64'),g.g_mjd));R=[]
for f in glob.glob('data/rvs/EPOCH_SPECTRUM_RVS_*.csv'):
    d=pd.read_csv(f);t=T.get(int(d.transit_id.iloc[0]),np.nan);d=d[np.isfinite(d.flux)&np.isfinite(d.flux_error)&(d.flux_error>0)]
    if len(d)>300 and np.isfinite(t):R.append((t,d.wavelength.values,d.flux.values,d.flux_error.values))
R.sort(key=lambda r:r[0]);t=np.array([r[0] for r in R]);print(len(R),'epoch spectra; quiet',(t<58610).sum(),'; after 1 July 2019',(t>58660).sum(),'dates',[(pd.Timestamp('1858-11-17')+pd.Timedelta(days=x)).strftime('%Y-%m-%d') for x in t[t>58660]])
C=2.998e5;L=np.array([850.036,854.444,866.452]);V=np.arange(-900,901,10.)            # Gaia RVS wavelengths are vacuum
def vstack(sel):
    """flux relative to local continuum as a function of velocity, three lines together"""
    N=np.zeros((3,len(V)));D=np.zeros((3,len(V)))
    for i in np.where(sel)[0]:
        _,w,f,e=R[i]
        for k,l0 in enumerate(L):
            v=(w/l0-1)*C;m=np.abs(v)<905;b=np.round((v[m]+900)/10).astype(int);ok=(b>=0)&(b<len(V));np.add.at(N[k],b[ok],(f[m]/e[m]**2)[ok]);np.add.at(D[k],b[ok],(1/e[m]**2)[ok])
    S=np.where(D>0,N/np.maximum(D,1e-12),np.nan);E=np.where(D>0,1/np.sqrt(np.maximum(D,1e-12)),np.nan)
    c=np.array([np.nanmedian(S[k][(np.abs(V-25)>150)]) for k in range(3)])[:,None];S=S/c;E=E/c;w=np.where(np.isfinite(S),1/E**2,0);return np.nansum(np.nan_to_num(S)*w,0)/w.sum(0),w.sum(0)**-.5,S,E
def mf(d,s,sig=45.):
    """matched filter: line strength and S/N at every velocity"""
    o=[]
    for v in V:
        p=np.exp(-(V-v)**2/2/sig**2);p=p-p.mean();o.append(((d*p/s**2).sum()/(p*p/s**2).sum(),(d*p/s**2).sum()/np.sqrt((p*p/s**2).sum())))
    return np.array(o).T
q,a=t<58610,t>58660;mq,sq,Sq,Eq=vstack(q);ma,sa,Sa,Ea=vstack(a);i0=np.argmin(abs(V-25.7))
for lab,m,s in(('quiet',mq,sq),('after',ma,sa)):
    A,Z=mf(m,s);print(f'{lab}: line depth(+emission) at stellar velocity {A[i0]:+.3f}, S/N {Z[i0]:+.1f}; strongest anywhere S/N {Z[np.argmax(abs(Z))]:+.1f} at {V[np.argmax(abs(Z))]:+.0f} km/s')
A,Z=mf(ma-mq,np.hypot(sa,sq));off=np.abs(V-25.7)>200;print(f'after minus quiet: {A[i0]:+.3f}, S/N {Z[i0]:+.1f}; peak S/N {Z.max():.1f} at {V[Z.argmax()]:+.0f} km/s; largest |S/N| at unrelated velocities {np.abs(Z[off]).max():.1f}')
for k,n in enumerate(('850','854','866')):
    d=np.nan_to_num(Sa[k]-Sq[k]);s=np.where(np.isfinite(Ea[k]),np.hypot(Ea[k],Eq[k]),1e3);x=mf(d,s);print('   line',n,'change',round(x[0][i0],3),'S/N',round(x[1][i0],1))
rng=np.random.default_rng(4);qi=np.where(q)[0];M=[]
for _ in range(500):
    p=rng.choice(qi,a.sum(),replace=False);s1=np.zeros(len(t),bool);s1[p]=True;s2=q&~s1;m1,e1,_,_=vstack(s1);m2,e2,_,_=vstack(s2);M.append(mf(m1-m2,np.hypot(e1,e2))[1][i0])
M=np.array(M);print('500 random groups of',a.sum(),'quiet spectra: S/N spread %.2f, max |S/N| %.1f, as strong as observed: %d'%(M.std(),abs(M).max(),(M>=Z[i0]).sum()))
