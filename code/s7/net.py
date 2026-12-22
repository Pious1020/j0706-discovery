"""Shared HTTP helpers: retries with backoff; no sleep loops of our own."""
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

def session(total=5, backoff=2, pool=16):
    s = requests.Session()
    r = Retry(total=total, connect=total, read=total, backoff_factor=backoff,
              status_forcelist=[429, 500, 502, 503, 504], allowed_methods=None,
              raise_on_status=False)
    a = HTTPAdapter(max_retries=r, pool_maxsize=pool)
    s.mount('https://', a); s.mount('http://', a)
    s.headers['User-Agent'] = 'astro-research-client/1.0'
    return s

# ---- TAP ----
import io, sys, time as _t
import pandas as pd
DATALAB = 'https://datalab.noirlab.edu/tap'
ESA = 'https://gea.esac.esa.int/tap-server/tap'
_S = None

def S():
    global _S
    if _S is None:
        _S = session()
    return _S

def tap(q, url=DATALAB, timeout=600, maxrec=None):
    data = {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': q}
    if maxrec: data['MAXREC'] = str(maxrec)
    r = S().post(url + '/sync', data=data, timeout=timeout)
    txt = r.text
    if r.status_code != 200 or txt.lstrip().startswith('<'):
        raise RuntimeError(f'TAP {r.status_code}: {txt[:600]}')
    return pd.read_csv(io.StringIO(txt))
