"""Cleaner TESS photometry with control: same aperture and detrending on J0706 and on every other isolated star of similar brightness inside the same cutouts."""
import numpy as np,pandas as pd,glob,warnings,pickle,requests,io,os
from astropy.io import fits
from astropy.wcs import WCS
warnings.simplefilter('ignore');RA,DE=106.70010,-50.96390
f='gaia_field.csv'
if not os.path.exists(f):
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY="SELECT source_id,ra,dec,phot_g_mean_mag AS g,phot_rp_mean_mag AS rp,bp_rp FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',106.7001,-50.9639,0.09)) AND phot_rp_mean_mag<17.5"),timeout=90);open(f,'w').write(r.text)
G=pd.read_csv(f);G['sep']=np.hypot((G.ra-RA)*np.cos(np.radians(DE)),G.dec-DE)*3600;me=G.sep.idxmin();print(len(G),'Gaia stars; target rp',G.rp[me],'nearest neighbours:',G[G.sep.between(3,60)][['sep','rp']].sort_values('sep').round(2).values.tolist()[:8])
def cube(f):
    h=fits.open(f);d=h[1].data;w=WCS(h[2].header);t=d['TIME'].astype(float);F=d['FLUX'].astype(float);ok=np.isfinite(t)&(d['QUALITY']==0)&np.isfinite(F).all((1,2))&(np.abs(F).sum((1,2))>0);t,F=t[ok],F[ok];yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];med=np.median(F,0);m=med<np.percentile(med,35);A=np.column_stack([np.ones(m.sum()),xx[m]-7,yy[m]-7]);c=np.linalg.lstsq(A,F[:,m].T,rcond=None)[0];B=c[0][:,None,None]+c[1][:,None,None]*(xx-7)+c[2][:,None,None]*(yy-7);lev=c[0];g=lev<np.median(lev)+max(5*1.4826*np.median(abs(lev-np.median(lev))),15);return t[g],(F-B)[g],lev[g],w
def star(t,F,lev,x,y,flux,rap=1.5):
    yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];W=np.clip(rap-np.hypot(xx-x,yy-y)+.5,0,1);s=(F*W).sum((1,2));bt=np.floor(t*12);u=np.unique(bt);b=np.array([[t[bt==k].mean(),np.median(s[bt==k]),np.median(lev[bt==k])] for k in u if (bt==k).sum()>=max(3,.4*np.median(np.bincount((bt-bt.min()).astype(int))))]);T,y_,L=b.T
    M=np.column_stack([np.ones(len(T)),(T-T.mean()),(T-T.mean())**2,L-L.mean()]);gap=np.where(np.diff(T)>.8)[0];
    for k in gap:M=np.column_stack([M,(np.arange(len(T))>k).astype(float),np.where(np.arange(len(T))>k,T-T[k],0)])
    m=np.ones(len(T),bool)
    for _ in range(4):c=np.linalg.lstsq(M[m],y_[m],rcond=None)[0];r=y_-M@c;m=abs(r)<4*1.4826*np.median(abs(r[m]))
    return T,r/flux
if __name__=='__main__':
    OUT={};rows=[]
    for f in sorted(glob.glob('tess/s*.fits')):
        s=int(f[-8:-5]);t,F,lev,w=cube(f);g=G.copy();g['x'],g['y']=w.all_world2pix(g.ra,g.dec,0);R=[]
        tgt=g.loc[me];T,r=star(t,F,lev,tgt.x,tgt.y,10**(-.4*(tgt.rp-.1-20.44)));OUT[s]=(T,r)
        for i,q in g.iterrows():
            if i==me or not(2<q.x<12 and 2<q.y<12) or abs(q.rp-tgt.rp)>.9:continue
            nb=g[(g.index!=i)&(np.hypot(g.x-q.x,g.y-q.y)<2.2)];
            if len(nb) and (10**(-.4*(nb.rp-q.rp))).sum()>.5:continue
            if np.hypot(q.x-tgt.x,q.y-tgt.y)<2.6:continue
            _,rr=star(t,F,lev,q.x,q.y,10**(-.4*(q.rp-.1-20.44)));R.append(1.4826*np.median(abs(rr))*100*10**(.4*(tgt.rp-q.rp)*.0))
        sc=1.4826*np.median(abs(r))*100;rows.append((s,len(T),sc,np.percentile(r,[1,99])*100,np.round(sorted(R),2)));print(f'S{s:02d}: J0706 2-h scatter {sc:.2f}%  1-99 percentile {np.percentile(r,1)*100:+.1f} to {np.percentile(r,99)*100:+.1f}% | control stars {np.round(sorted(R),2)}',flush=True)
    pickle.dump(OUT,open('tess2.pkl','wb'))
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,3,figsize=(18,11),sharey=True);ax=ax.ravel()
    for a,(s,(T,r)) in zip(ax,OUT.items()):a.plot(T-T[0],r*100,'k.-',ms=2,lw=.5);a.set_title(f'S{s} {pd.Timestamp("2014-12-08")+pd.Timedelta(days=T[0]):%Y-%m}',fontsize=9);a.axhline(0,c='r',lw=.4);a.set_ylim(-9,9)
    plt.tight_layout();plt.savefig('tess.png',dpi=55)
