import io, zipfile, os
from concurrent.futures import ThreadPoolExecutor
from net import session
from common import RA, DEC

def get(sec):
    s = session(total=4, backoff=3)
    r = s.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut', params={'ra': RA, 'dec': DEC, 'x': 13, 'y': 13, 'sector': sec, 'units': 'px'}, timeout=1800)
    if r.status_code != 200 or r.content[:2] != b'PK':
        return sec, f'{r.status_code} {r.text[:200]}'
    z = zipfile.ZipFile(io.BytesIO(r.content))
    for n in z.namelist():
        z.extract(n, '../data/tess')
    return sec, ','.join(z.namelist())

with ThreadPoolExecutor(3) as ex:
    for sec, msg in ex.map(get, [6, 7, 8, 33, 34, 35, 61, 62, 87, 88, 89]):
        print(sec, msg, flush=True)
