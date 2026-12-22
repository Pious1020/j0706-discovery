"""Pick comparison stars and download their NEOWISE single exposures together with the target."""
import numpy as np, pandas as pd
from net import tap
from gator_multi import multi, parse, COLS
import gator_multi as G
from common import RA, DEC

g = tap("SELECT source_id, ra, dec, phot_g_mean_mag AS g, bp_rp, parallax, pmra, pmdec, ruwe FROM gaia_dr3.gaia_source "
        f"WHERE q3c_radial_query(ra,dec,{RA},{DEC},0.15)='t' AND phot_g_mean_mag BETWEEN 14.5 AND 16.8 AND bp_rp BETWEEN 1.4 AND 3.5", timeout=300)
g['sep'] = np.hypot((g.ra - RA) * np.cos(np.radians(DEC)), g.dec - DEC) * 3600
# isolated comparison stars: no other bright source within 8 arcsec
allg = tap("SELECT ra, dec, phot_g_mean_mag AS g FROM gaia_dr3.gaia_source "
           f"WHERE q3c_radial_query(ra,dec,{RA},{DEC},0.16)='t' AND phot_g_mean_mag < 19.5", timeout=300)
iso = []
for x in g.itertuples():
    d = np.hypot((allg.ra - x.ra) * np.cos(np.radians(DEC)), allg.dec - x.dec) * 3600
    iso.append(((d < 10) & (d > 0.5)).sum() == 0)
c = g[np.array(iso) & (g.sep > 30)].sort_values('sep').head(10).reset_index(drop=True)
print(c.round(3).to_string())
c.to_csv('../data/neighbours.csv', index=False)
txt = G.multi(c, radius=3.0, timeout=1800)
d = parse(txt)
d.to_csv('../data/neighbours_neowise.csv', index=False)
print('frames', len(d), d.cntr_01.value_counts().sort_index().to_dict())
