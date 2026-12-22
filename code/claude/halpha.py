"""How much H-alpha could hide in the Gaia epoch BP/RP spectra after the onset? Epoch-level data, bootstrap over transits, injected lines as the control."""
import numpy as np,pandas as pd
X=pd.read_csv('data/gaia_dr4_epoch_xp.csv');g=pd.read_csv('out/gaia_epoch_clean.csv');T=dict(zip(g.transit_id.astype('int64'),g.g_mjd))
ar=lambda s:np.array([float(v) if v.strip() not in('NaN','null','') else np.nan for v in str(s).strip('()').split(',')])
R=pd.read_csv('out/xp_rp.csv');rng=np.random.default_rng(2)
# map pseudo-wavelength to nm with S7's own table (monotonic in the stacked file)
rows=[]
for r in X.itertuples():
    t=T.get(int(r.transit_id),np.nan);p,f,e=ar(r.rp_pseudo_wavelength),ar(r.rp_flux),ar(r.rp_flux_error);n=min(len(p),len(f),len(e))
    if n>20 and np.isfinite(t):rows.append((t,p[:n],f[:n],e[:n]))
t=np.array([r[0] for r in rows]);q=t<58610;a=t>58660;print('RP spectra quiet',q.sum(),'after',a.sum())
grid=np.arange(0,60,1.);F=np.array([np.interp(grid,r[1][np.isfinite(r[2])],r[2][np.isfinite(r[2])]) for r in rows])
try:
    from gaiaxpy.core.dispersion_function import read_config_file
    tab=read_config_file('dr4');k=tab.dropna(subset=['rp_pwl']).sort_values('rp_pwl');wl=np.interp(grid,k['rp_pwl'].values,k.wl_nm.values)
except Exception as x:print('dispersion',repr(x)[:80]);raise
s=(wl>625)&(wl<780);i=np.argmin(abs(wl-656.5));disp=abs(np.gradient(wl)[i])
# throw out transits whose total flux or shape is broken (contaminated or truncated windows)
tot=np.nansum(F[:,s],1);med=np.median(tot[q]);shape=np.array([np.nanmax(abs(f[s]/tot_-np.median(F[q][:,s]/tot[q][:,None],0)))/np.median(F[q][:,s]/tot[q][:,None]) for f,tot_ in zip(F,tot)]);ok=(abs(tot/med-1)<.35)&(shape<.25);print('usable: quiet',(q&ok).sum(),'after',(a&ok).sum(),'| RP sampling at H-alpha %.1f nm'%disp)
qi,ai=np.where(q&ok)[0],np.where(a&ok)[0];x=(wl[s]-700)/70
def fit(A,Q,fw,add=0.):
    c0=F[Q].mean(0);D=F[A].mean(0)-c0;c=c0[i];L=np.exp(-(wl-656.5)**2/2/(fw/2.355)**2);D=D+add/10/(fw*1.0645)*c*L          # line of equivalent width `add` (A) on the quiet continuum
    M=np.column_stack([np.ones(s.sum()),x,x*x,L[s]]);k=np.linalg.lstsq(M,D[s],rcond=None)[0];return k[3]*fw*1.0645*10/c
for fw in (2.0*disp,2.8*disp):
    W=fit(ai,qi,fw);B=np.array([fit(rng.choice(ai,len(ai)),rng.choice(qi,len(qi)),fw) for _ in range(1000)]);N=[]
    for _ in range(1000):p=rng.permutation(qi);N.append(fit(p[:len(ai)],p[len(ai):],fw))
    N=np.array(N);e=max(B.std(),N.std());print('line width %.0f nm: H-alpha emission added = %+.1f A; error from resampling %.1f, from random quiet groups %.1f (mean %+.1f); 3-sigma upper limit %.1f A; injected 20 A returns %.1f'%(fw,W,B.std(),N.std(),N.mean(),max(W,0)+3*e,fit(ai,qi,fw,20.)-W))
