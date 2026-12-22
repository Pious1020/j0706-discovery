"""Is the dust lumpy? Period search in the individual NEOWISE exposures after the event, each visit normalised by its own mean."""
import numpy as np,pandas as pd
D=pd.read_csv('../data/cand/J070648_neowise.csv');D=D[(D.qual_frame>0)&(D.w1rchi2<5)&(D.w2rchi2<5)&(D.saa_sep>-5)].sort_values('mjd').reset_index(drop=True);D['v']=(D.mjd.diff()>30).cumsum()
F1,F2=309.54,171.79;f=lambda z,m:z*10**(-.4*m)*1e3;b1,b2=f(F1,12.282),f(F2,12.132);D['x1']=f(F1,D.w1mpro)-b1;D['x2']=f(F2,D.w2mpro)-b2;D['s1']=.921*D.w1sigmpro*f(F1,D.w1mpro);D['s2']=.921*D.w2sigmpro*f(F2,D.w2mpro)
def prep(q):
    a=[]
    for _,g in q.groupby('v'):
        if len(g)<10:continue
        g=g.copy();
        for b in('1','2'):m=np.average(g['x'+b],weights=1/g['s'+b]**2);g['r'+b]=(g['x'+b]-m)/m if m>.5 else (g['x'+b]-m)/(b1 if b=='1' else b2);g['q'+b]=np.hypot(g['s'+b],.01*(m+(b1 if b=='1' else b2)))/(m if m>.5 else (b1 if b=='1' else b2))
        a.append(g)
    return pd.concat(a)
post=prep(D[D.mjd>58700]);pre=prep(D[(D.mjd<58600)&(D.mjd>56600)])
for n,q in(('before',pre),('after',post)):print(n,'exposures',len(q),'reduced chi2 of within-visit scatter: W1 %.2f W2 %.2f'%((q.r1**2/q.q1**2).sum()/(len(q)-q.v.nunique()),(q.r2**2/q.q2**2).sum()/(len(q)-q.v.nunique())),'| W1-W2 residual correlation %.2f'%np.corrcoef(q.r1,q.r2)[0,1])
for v,g in post.groupby('v'):print('  visit',(pd.Timestamp('1858-11-17')+pd.Timedelta(days=g.mjd.mean())).date(),'n',len(g),'span %.2f d'%np.ptp(g.mjd),'rms W1 %.3f (noise %.3f) W2 %.3f (noise %.3f)'%(g.r1.std(),g.q1.mean(),g.r2.std(),g.q2.mean()),'corr %.2f'%np.corrcoef(g.r1,g.r2)[0,1])
P=1/np.arange(1/20.,1/.12,2e-4)
def power(q,P,free=True):
    """delta chi2 of a sinusoid at each period; phase and amplitude free for every visit (free=True) or shared by all"""
    out=np.zeros(len(P))
    G=[g for _,g in q.groupby('v')] if free else [q]
    for g in G:
        t=g.mjd.values
        y=np.r_[g.r1.values,g.r2.values];w=np.r_[1/g.q1.values**2,1/g.q2.values**2];tt=np.r_[t,t];one1=np.r_[np.ones(len(t)),np.zeros(len(t))];one2=1-one1
        # remove per-band means, then a 2-parameter fit solved analytically
        for i in range(0,len(P),4000):
            p=P[i:i+4000];c,s=np.cos(2*np.pi*tt[:,None]/p),np.sin(2*np.pi*tt[:,None]/p)
            for o in(one1,one2):
                k=w*o;c=c-o[:,None]*(k@c/k.sum());s=s-o[:,None]*(k@s/k.sum())
            yy=y-one1*((w*one1)@y/(w*one1).sum())-one2*((w*one2)@y/(w*one2).sum());cc,ss,cs=w@(c*c),w@(s*s),w@(c*s);yc,ys=(w*yy)@c,(w*yy)@s;d=cc*ss-cs**2;out[i:i+4000]+=(yc**2*ss-2*yc*ys*cs+ys**2*cc)/np.maximum(d,1e-9)
    return out
for lab,q in(('AFTER',post),('BEFORE (control)',pre)):
    pw=power(q,P);o=[];z=pw.copy()
    for _ in range(6):
        i=z.argmax();o.append((round(P[i],4),round(z[i],1)));z[abs(1/P-1/P[i])<.03]=0
    print(lab,'best periods (days, delta chi2):',o)
    rng=np.random.default_rng(1);M=[]
    for _ in range(60):
        s=q.copy()
        # shuffle residual pairs inside each visit: keeps noise and amplitude, destroys timing
        for v,g in q.groupby('v'):
            k=rng.permutation(len(g));s.loc[g.index,['r1','r2','q1','q2']]=g[['r1','r2','q1','q2']].values[k]
        M.append(power(s,P[::4]).max())
    print('   shuffled maxima: median %.0f, 95%% %.0f, max %.0f'%(np.median(M),np.percentile(M,95),max(M)))
