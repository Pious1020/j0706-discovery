"""Multi-position NEOWISE single-exposure search through IRSA Gator table upload."""
import sys, time
from io import StringIO
import numpy as np, pandas as pd
from net import session

COLS = 'ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1snr,w2snr,w1rchi2,w2rchi2,qual_frame,qi_fact,cc_flags,saa_sep,moon_masked'


def ipac_table(s):
    lines = ['|       ra    |      dec    |', '|   double    |   double    |']
    for r in s.itertuples():
        lines.append(f' {r.ra:13.7f} {r.dec:13.7f}')
    return '\n'.join(lines) + '\n'


def multi(s, radius=3.0, timeout=900):
    sess = session(total=3, backoff=3)
    data = {'catalog': 'neowiser_p1bs_psd', 'spatial': 'Upload', 'uradius': str(radius), 'uradunits': 'arcsec',
            'outfmt': '1', 'selcols': COLS}
    files = {'filename': ('pos.tbl', ipac_table(s))}
    r = sess.post('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query', data=data, files=files, timeout=timeout)
    txt = r.text
    if r.status_code != 200 or 'struct stat="ERROR"' in txt:
        raise RuntimeError(f'{r.status_code} {txt[:600]}')
    return txt


def parse(txt):
    lines = txt.splitlines()
    hdr = [l for l in lines if l.startswith('|')]
    names = [c.strip() for c in hdr[0].strip('|').split('|')]
    # fixed-width parse using header bar positions
    bars = [i for i, ch in enumerate(hdr[0]) if ch == '|']
    colspecs = [(a, b) for a, b in zip(bars[:-1], bars[1:])]
    body = '\n'.join(l for l in lines if l and l[0] not in '\\|')
    return pd.read_fwf(StringIO(body), colspecs=colspecs, names=names, na_values=['null'])


if __name__ == '__main__':
    s = pd.read_csv(sys.argv[1])
    t = time.time()
    txt = multi(s)
    d = parse(txt)
    print('rows', len(d), 'cols', list(d.columns), round(time.time() - t, 1))
    print(d.head().to_string())
    print(d.iloc[:, 0].value_counts().sort_index().head(20))
