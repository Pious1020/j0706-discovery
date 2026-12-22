"""2010 WISE single exposures (AllWISE multi-epoch table) for the target."""
from net import session
from gator_multi import parse
from common import RA, DEC
r = session(total=3).get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query', params={
    'catalog': 'allwise_p3as_mep', 'spatial': 'cone', 'radius': '3', 'radunits': 'arcsec', 'objstr': f'{RA} {DEC}', 'outfmt': '1',
    'selcols': 'ra,dec,mjd,w1mpro_ep,w1sigmpro_ep,w2mpro_ep,w2sigmpro_ep,w3mpro_ep,w3sigmpro_ep,qual_frame,cc_flags_ep' if False else 'ra,dec,mjd,w1mpro_ep,w1sigmpro_ep,w2mpro_ep,w2sigmpro_ep,w3mpro_ep,w3sigmpro_ep'}, timeout=600)
if 'struct stat="ERROR"' in r.text:
    raise SystemExit(r.text[:600])
d = parse(r.text); d.to_csv('../data/target_mep.csv', index=False)
print(len(d)); d['visit'] = (d.mjd.diff() > 30).cumsum()
print(d.groupby('visit')[['mjd', 'w1mpro_ep', 'w2mpro_ep', 'w3mpro_ep']].median().round(3))
print(d.groupby('visit')[['w1mpro_ep', 'w2mpro_ep', 'w3mpro_ep']].count())
