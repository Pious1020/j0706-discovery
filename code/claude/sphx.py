"""SPHEREx individual exposures of J0706-5057 and comparison stars, same stamp, same aperture."""
import json,sys,os,pickle,warnings,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor,as_completed
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0,'/Users/piousvir/Documents/math/space/tools');import simid
warnings.simplefilter('ignore');RA,DE=106.70005,-50.96380           # epoch ~2025.9
BAD=sum(1<<b for b in [0,1,2,6,7,9,10,11,14,15,17,19,22,25]);H=56
def comps():
    f='comps.csv'
    if not os.path.exists(f):
        t=simid.S.get(simid.V,params={'-source':'II/328/allwise','-c':f'{RA:.6f}{DE:+.6f}','-c.rs':330,'-out':'RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,Jmag,Hmag,Kmag,ccf,ex','-out.max':3000},timeout=120).text.splitlines();k=[i for i,l in enumerate(t) if l.startswith('---')][-1];q=[l.split('\t') for l in t[k+1:] if l and l[0]!='#'];R=[]
        for r in q:
            try:R.append([float(x) for x in r[:9]]+[r[9].strip(),r[10].strip()])
            except ValueError:pass
        D=pd.DataFrame(R,columns='ra dec W1 e1 W2 e2 J H K ccf ex'.split());D['iso']=[min([999]+[np.hypot((a-x)*np.cos(np.radians(DE)),b-y)*3600 for x,y,w in zip(D.ra,D.dec,D.W1) if (x,y)!=(a,b) and w<m+2]) for a,b,m in zip(D.ra,D.dec,D.W1)]
        D['sep']=np.hypot((D.ra-RA)*np.cos(np.radians(DE)),D.dec-DE)*3600;D.to_csv('allwise_5arcmin.csv',index=False);D[(D.W1<13.6)&(D.W1>8.5)&(D.iso>19)&(D.sep>30)&(abs(D.W1-D.W2)<.12)].sort_values('W1').head(18).to_csv(f,index=False)
    return pd.read_csv(f)
def urls():
    from astroquery.ipac.irsa import Irsa
    out=set()
    for c in ('spherex_dr1','spherex_qr3'):
        try:
            r=Irsa.query_sia(pos=(SkyCoord(RA,DE,unit='deg'),1*u.arcsec),collection=c);n=0
            for row in r:
                ca=json.loads(str(row['cloud_access']))['aws'];out.add(f"s3://{ca['bucket_name']}/{ca['key']}");n+=1
            print(c,n,flush=True)
        except Exception as e:print(c,repr(e)[:150],flush=True)
    return sorted(out)
def one(url,S,raps=(2.,3.)):
    with fits.open(url,use_fsspec=True,fsspec_kwargs={'anon':True,'default_block_size':2**16,'default_cache_type':'blockcache'}) as h:
        hd=h['IMAGE'].header;w=WCS(hd);x,y=[float(v) for v in w.world_to_pixel(SkyCoord(RA,DE,unit='deg'))]
        if not(12<x<2027 and 12<y<2027):return []
        y0,y1,x0,x1=max(0,int(y)-H),min(2040,int(y)+H+1),max(0,int(x)-H),min(2040,int(x)+H+1);sl=(slice(y0,y1),slice(x0,x1))
        im=np.array(h['IMAGE'].section[sl],float)-np.array(h['ZODI'].section[sl],float);fl=np.array(h['FLAGS'].section[sl]).astype(np.int64);var=np.array(h['VARIANCE'].section[sl],float);t=h['WCS-WAVE'].data;gx,gy,val=[np.array(t[k][0],float) for k in('X','Y','VALUES')];mjd=hd.get('MJD-AVG');ps=abs(np.linalg.det(w.pixel_scale_matrix))*(np.pi/180)**2*1e9
    L=RegularGridInterpolator((gy,gx),val[...,0],bounds_error=False,fill_value=None);yy,xx=np.mgrid[y0:y1,x0:x1];g=np.isfinite(im)&((fl&BAD)==0);out=[]
    X,Y=w.world_to_pixel(SkyCoord(S.ra.values,S.dec.values,unit='deg'))
    for i,(a,b) in enumerate(zip(X,Y)):
        if not(x0+9<a<x1-9 and y0+9<b<y1-9):continue
        d=np.hypot(xx-a,yy-b);an=(d>5)&(d<9)&g
        if an.sum()<60:continue
        s=im[an];m=np.median(s)
        for _ in range(3):sd=1.4826*np.median(np.abs(s-m));s=s[np.abs(s-m)<2.5*sd];m=np.median(s)
        f=[]
        for r in raps:
            W=np.clip(r-d+.5,0,1);ok=g|(W==0)
            if not ok.all():f+=[np.nan,np.nan];continue
            q=W>0;f+=[((im[q]-m)*W[q]).sum()*ps,np.sqrt(np.nansum(var[q]*W[q])+(W.sum()*sd)**2/len(s))*ps]
        out.append((S.name_[i],float(L((b+1,a+1))),mjd,*f,url.split('/')[-1]))
    return out
if __name__=='__main__':
    C=comps();print(C.round(3).to_string(),flush=True);S=pd.concat([pd.DataFrame(dict(name_=['TARGET'],ra=[RA],dec=[DE])),pd.DataFrame(dict(name_=[f'c{i}' for i in range(len(C))],ra=C.ra,dec=C.dec))],ignore_index=True)
    U=urls();print(len(U),'exposures',flush=True);R=[];err=0
    with ThreadPoolExecutor(20) as ex:
        J=[ex.submit(one,q,S) for q in U]
        for n,f in enumerate(as_completed(J)):
            try:R+=f.result()
            except Exception as e:
                err+=1
                if err<4:print('ERR',repr(e)[:150],flush=True)
            if n%60==59:pd.DataFrame(R,columns='name wave mjd f2 e2 f3 e3 file'.split()).to_csv('sphx_raw.csv',index=False);print(n+1,len(R),err,flush=True)
    pd.DataFrame(R,columns='name wave mjd f2 e2 f3 e3 file'.split()).to_csv('sphx_raw.csv',index=False);print('done',len(R),'errors',err)
