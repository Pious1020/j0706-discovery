"""Full NEOWISE single exposures (with quality columns) for one position and its neighbours."""
import sys, time
import numpy as np, pandas as pd
from net import session
from gator_multi import parse

COLS = ('ra,dec,sigra,sigdec,mjd,w1mpro,w1sigmpro,w1snr,w1rchi2,w2mpro,w2sigmpro,w2snr,w2rchi2,nb,na,cc_flags,'
        'qual_frame,qi_fact,saa_sep,moon_masked,w1sat,w2sat,scan_id,frame_num,ph_qual')


def cone(ra, dec, r=3.0, table='neowiser_p1bs_psd'):
    s = session(total=3, backoff=3)
    r_ = s.get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',
               params={'catalog': table, 'spatial': 'cone', 'radius': str(r), 'radunits': 'arcsec', 'objstr': f'{ra} {dec}',
                       'outfmt': '1', 'selcols': COLS}, timeout=900)
    if r_.status_code != 200 or 'struct stat="ERROR"' in r_.text:
        raise RuntimeError(r_.text[:500])
    return parse(r_.text)


if __name__ == '__main__':
    name, ra, dec = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    d = cone(ra, dec, 3.0)
    d.to_csv(f'../data/cand/{name}_neowise.csv', index=False)
    print(name, len(d))
