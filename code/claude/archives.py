import requests,io,json,pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from concurrent.futures import ThreadPoolExecutor
S=requests.Session();S.mount('https://',HTTPAdapter(max_retries=Retry(total=3,backoff_factor=2,status_forcelist=[429,500,502,503,504],allowed_methods=frozenset(['GET','POST']))));S.mount('http://',HTTPAdapter(max_retries=2))
ra,de=106.70010,-50.96390
def tap(u,q,k='csv'):
    r=S.post(u,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT=k,QUERY=q),timeout=90);return r.status_code,r.text
def eso():
    c,t=tap('http://archive.eso.org/tap_obs/sync',f"SELECT TOP 50 object,ra,dec,prog_id,instrument,date_obs,dp_cat,dp_type,exposure FROM dbo.raw WHERE CONTAINS(POINT('',ra,dec),CIRCLE('',{ra},{de},0.0167))=1 ORDER BY date_obs DESC");return c,t[:1500]
def alma():
    c,t=tap('https://almascience.eso.org/tap/sync',f"SELECT TOP 20 target_name,s_ra,s_dec,proposal_id,band_list,t_min FROM ivoa.obscore WHERE CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{ra},{de},0.0167))=1");return c,t[:800]
def mast():
    p=dict(service='Mast.Caom.Cone',params=dict(ra=ra,dec=de,radius=.005),format='json',pagesize=2000,page=1);r=S.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(p)},timeout=90).json();d=pd.DataFrame(r.get('data',[]));return 200,(d.groupby(['obs_collection','instrument_name']).size().to_dict() if len(d) else 'none')
def gemini():
    r=S.get(f'https://archive.gemini.edu/jsonsummary/notengineering/NotFail/ra={ra}/dec={de}/sr=60',timeout=60);return r.status_code,r.text[:300]
def soar():
    r=S.post('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=50',json={"outfields":["instrument","proposal","caldat","exposure","ifilter","obs_type","proc_type"],"search":[["ra_min",ra-.01,ra+.01],["dec_min",de-.01,de+.01]]},timeout=90);return r.status_code,r.text[:700]
def heasarc():
    o=[]
    for t in('chanmaster','xmmmaster','swiftmastr','numaster','nicermastr'):
        try:c,x=tap('https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync',f"SELECT TOP 5 * FROM {t} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.15))");o.append((t,c,max(0,x.strip().count(chr(10)))))
        except Exception as e:o.append((t,repr(e)[:40]))
    return 200,o
F=dict(ESO=eso,ALMA=alma,MAST=mast,Gemini=gemini,NOIRLab=soar,HEASARC=heasarc)
def go(k):
    try:return k,F[k]()
    except Exception as e:return k,('ERR',repr(e)[:150])
with ThreadPoolExecutor(6) as ex:
    from concurrent.futures import as_completed
    J=[ex.submit(go,k) for k in F]
    for f in as_completed(J):k,v=f.result();print('##',k,v[0],v[1],flush=True)
