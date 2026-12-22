"""TESS full-frame light curves of J0706-5057 from TESScut: rotation before and after the event, and dips."""
import requests,io,zipfile,os,sys,numpy as np,pandas as pd,warnings
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from astropy.io import fits
from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
warnings.simplefilter('ignore');S=requests.Session();S.mount('https://',HTTPAdapter(max_retries=Retry(total=6,backoff_factor=3,status_forcelist=[429,500,502,503,504])))
RA,DE=106.70010,-50.96390;os.makedirs('tess',exist_ok=True)
def sectors():
    j=S.get('https://mast.stsci.edu/tesscut/api/v0.1/sector',params=dict(ra=RA,dec=DE,radius='0m'),timeout=90).json();return [(int(r['sector']),r['camera'],r['ccd']) for r in j['results']]
def get(s):
    f=f'tess/s{s:03d}.fits'
    if not os.path.exists(f):
        r=S.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',params=dict(ra=RA,dec=DE,y=15,x=15,units='px',sector=s),timeout=600)
        if r.status_code!=200 or r.content[:2]!=b'PK':return s,f'http {r.status_code} {r.text[:80]}'
        z=zipfile.ZipFile(io.BytesIO(r.content));open(f,'wb').write(z.read(z.namelist()[0]))
    return s,'ok'
if __name__=='__main__':
    L=sectors();print(len(L),'sectors:',[l[0] for l in L],flush=True)
    with ThreadPoolExecutor(4) as ex:
        for r in ex.map(get,[l[0] for l in L]):print(r,flush=True)
