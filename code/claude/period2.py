import numpy as np,pandas as pd,sys,io,contextlib
with contextlib.redirect_stdout(io.StringIO()):exec(open('period.py').read().split("P=1/np.arange")[0])
def fit(g,p,nh=1):
    t=np.r_[g.mjd,g.mjd];y=np.r_[g.r1,g.r2];w=np.r_[1/g.q1**2,1/g.q2**2];n=len(g);C=[np.r_[np.ones(n),np.zeros(n)],np.r_[np.zeros(n),np.ones(n)]]
    for h in range(1,nh+1):C+=[np.cos(2*np.pi*h*t/p),np.sin(2*np.pi*h*t/p)]
    A=np.array(C).T;s=np.sqrt(w);c=np.linalg.lstsq(A*s[:,None],y*s,rcond=None)[0];r=y-A@c;return (w*r*r).sum(),c,A@c
P=1/np.arange(1/12.,1/.2,1e-3);TOT={1:0,2:0};print('per visit: n, span | chi2 flat | best single period, chi2 | chi2 at 2.48 d, amplitude, | with harmonic')
for v,g in post.groupby('v'):
    if len(g)<12:continue
    c0=((np.r_[g.r1,g.r2]-np.r_[np.full(len(g),np.average(g.r1,weights=1/g.q1**2)),np.full(len(g),np.average(g.r2,weights=1/g.q2**2))])**2*np.r_[1/g.q1**2,1/g.q2**2]).sum()
    X=np.array([fit(g,p)[0] for p in P]);i=X.argmin();a,c,_=fit(g,2.4814);b,c2,_=fit(g,2.4814,2);ok=P[X<X.min()+12];print('  %s n=%d span %.1f | %.0f | P=%.3f chi2 %.0f (range %.2f-%.2f) | %.0f, amp %.3f phase %.2f | %.0f'%((pd.Timestamp('1858-11-17')+pd.Timedelta(days=g.mjd.mean())).date(),len(g),np.ptp(g.mjd),c0,P[i],X[i],ok.min(),ok.max(),a,np.hypot(c[2],c[3]),(np.arctan2(c[3],c[2])/2/np.pi)%1,b))
# common period, free phase and amplitude per visit, with and without a harmonic; finer grid
Q=np.arange(.3,9,.0008);S1=np.zeros(len(Q));S2=np.zeros(len(Q));n2=0;c0t=0
for v,g in post.groupby('v'):
    if len(g)<12:continue
    S1+=np.array([fit(g,p)[0] for p in Q]);S2+=np.array([fit(g,p,2)[0] for p in Q]);n2+=2*len(g)
for lab,S,k in(('sinusoid',S1,4),('with harmonic',S2,6)):
    z=S.copy();o=[]
    for _ in range(8):
        i=z.argmin();o.append((round(Q[i],3),round(S[i])));z[abs(Q-Q[i])<.04*Q[i]]=1e9
    print(lab,'data points',n2,'best common periods',o)
np.savez('period_scan.npz',P=Q,S1=S1,S2=S2)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
V=[g for _,g in post.groupby('v') if len(g)>=12];fig,ax=plt.subplots(3,4,figsize=(17,9));ax=ax.ravel()
for a,g in zip(ax,V):
    t=g.mjd-g.mjd.min();a.errorbar(t,g.r1,g.q1,fmt='o',ms=4,c='#2563eb');a.errorbar(t,g.r2,g.q2,fmt='o',ms=4,c='#d9480f');tt=np.linspace(0,t.max(),300);_,c,_=fit(g,2.4814);a.plot(tt,c[2]*np.cos(2*np.pi*(tt+g.mjd.min())/2.4814)+c[3]*np.sin(2*np.pi*(tt+g.mjd.min())/2.4814),'k-',lw=1);a.set_title(str((pd.Timestamp('1858-11-17')+pd.Timedelta(days=g.mjd.mean())).date()))
ax[len(V)].plot(Q,S1,lw=.7);ax[len(V)].set_title('chi2 vs period');plt.tight_layout();plt.savefig('visits.png',dpi=60)
