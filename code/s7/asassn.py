from pyasassn.client import SkyPatrolClient
import pandas as pd
c = SkyPatrolClient(verbose=False)
print(c.catalogs.master_list.col_names if hasattr(c.catalogs, 'master_list') else '')
r = c.cone_search(106.700103, -50.963911, radius=8, units='arcsec', catalog='master_list')
print(r.to_string())
if len(r):
    ids = [int(x) for x in r.asas_sn_id]
    lcs = c.query_list(ids, catalog='master_list', id_col='asas_sn_id', download=True, threads=2)
    d = lcs.data
    d.to_csv('../data/asassn_lc.csv', index=False)
    print(len(d), d.columns.tolist())
    print(d.head().to_string())
