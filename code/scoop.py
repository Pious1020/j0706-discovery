"""Prior-claim check for one object, in the places where people post finds within days: Skydex, Sciscape, Zenodo, OpenAlex, arXiv, GitHub code, TNS, VSX, SIMBAD.
usage: scoop.py ra dec id1 id2 ...   (decimal degrees; ids: Gaia DR3 number, WISE or 2MASS J-name, TIC)
Run it BEFORE calling anything new. Skydex text needs a local clone, refreshed with: git -C space/front/scoop/skydex_repo pull
Lesson of 22 Dec 2026: SIMBAD, arXiv and the MPC were empty for two objects that others had posted 10 to 20 days earlier on Zenodo, Skydex and GitHub."""
import sys,re,glob,os,subprocess,requests,numpy as np,urllib.parse as up
from requests.adapters import HTTPAdapter;from urllib3.util.retry import Retry
S=requests.Session();S.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=2,status_forcelist=[429,500,502,503,504])))
R=os.environ.get('SKYDEX_REPO','./skydex_repo')  # local clone of the Skydex findings repo
def skydex(ra,de,ids,r=25):
    o=[]
    for i in ids:o+=subprocess.run(['git','-C',R,'grep','-l','-F',i,'HEAD','--','findings'],capture_output=True,text=True).stdout.split()
    P=re.compile(r'ra_deg:\s*"?([\d.]+)"?\s*\n\s*dec_deg:\s*"?([+\-]?[\d.]+)');D=re.compile(r'(?<![\d.])(\d{1,3}\.\d{2,8})\s*(?:deg|°)?\s*[,/ |]+\s*([+\-−]?\d{1,2}\.\d{2,8})')
    for f in glob.glob(R+'/findings/*.md'):
        t=open(f,errors='replace').read()
        for rx in(P,D):
            for m in rx.finditer(t):
                a,b=float(m[1]),float(m[2].replace('−','-'))
                if a<360 and abs(b)<90 and np.hypot(((a-ra+180)%360-180)*np.cos(np.radians(de)),b-de)*3600<r:o.append('position in '+os.path.basename(f))
    return sorted(set(x.replace('HEAD:findings/','') for x in o))[:6]
def js(u,**p):return S.get(u,params=p,timeout=60).json()
def run(ra,de,ids):
    out={}
    def put(k,f):
        try:out[k]=f() or 'none'
        except Exception as e:out[k]='FAILED '+repr(e)[:70]
    put('Skydex',lambda:skydex(ra,de,ids));put('Sciscape',lambda:[x.get('title','')[:90] for i in ids for x in (js('https://sciscape.io/api/search',q=i).get('results') or js('https://sciscape.io/api/search',q=i).get('publications') or js('https://sciscape.io/api/search',q=i).get('items') or [])][:4])
    put('Zenodo',lambda:[x['metadata']['publication_date']+' '+x['metadata']['title'][:90] for i in ids for x in js('https://zenodo.org/api/records',q='"%s"'%i,size=4)['hits']['hits']][:5])
    put('OpenAlex',lambda:[w['publication_date']+' '+(w['title'] or '')[:90] for i in ids for w in js('https://api.openalex.org/works',search='"%s"'%i,**{'per-page':3})['results']][:5])
    put('arXiv',lambda:[t for i in ids for t in re.findall(r'<title>(.*?)</title>',S.get('https://export.arxiv.org/api/query',params=dict(search_query='all:"%s"'%i,max_results=3),timeout=90).text,re.S)[1:]][:4])
    put('GitHub',lambda:[l[:110] for i in ids for l in subprocess.run(['gh','search','code',i,'--limit','3'],capture_output=True,text=True,timeout=60).stdout.splitlines()][:5])
    def tns():
        r=S.get('https://www.wis-tns.org/search',params=dict(ra=ra,decl=de,radius=5,coords_unit='arcsec',format='csv',num_page=5),timeout=90)
        if r.status_code!=200 or not r.text.startswith('"ID"'):raise RuntimeError('http %d'%r.status_code)
        return [l[:90] for l in r.text.splitlines()[1:]][:3]
    put('TNS',tns)
    put('VSX',lambda:[l.strip()[:90] for l in [x for x in S.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'B/vsx/vsx','-c':'%.5f%+.5f'%(ra,de),'-c.rs':6,'-out':'Name,Type'},timeout=80).text.splitlines() if x and x[0]!='#'][3:]][:2])
    def sim():
        for i in ids:
            n=('Gaia DR3 '+i) if i.isdigit() and len(i)>14 else i;t=S.get('https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oIx/S?'+up.quote_plus(n),timeout=100).text
            if 'oid>' in t:return [re.search('<oname>(.*?)<',t)[1]+' type '+re.search('<otype>(.*?)<',t)[1]+' refs '+(re.search('<nrefs>(.*?)<',t) or [0,'?'])[1]]
    put('SIMBAD',sim);return out
if __name__=='__main__':
    T=run(float(sys.argv[1]),float(sys.argv[2]),sys.argv[3:])
    for k,v in T.items():print('%-9s %s'%(k,v))
    bad=[k for k,v in T.items() if str(v).startswith('FAILED')]
    if bad:print('NOT CHECKED (service failed), so not evidence of novelty:',', '.join(bad))
    print('Not covered: ADS full text, private or proprietary holdings, forum posts (rubin.community).')
