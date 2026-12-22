"""Gaia DR3/DR4 parameters, RV, emission flags, comoving companions; SkyMapper colours of ordinary M dwarfs."""
import numpy as np, pandas as pd
from net import tap, ESA
from common import RA, DEC, GAIA3

pd.set_option('display.width', 220)
for q, url in [
    (f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={GAIA3}", ESA),
    (f"SELECT source_id, classlabel_espels, classprob_espels_bestar, classprob_espels_ttauristar, classprob_espels_dmestar, ew_espels_halpha, ew_espels_halpha_uncertainty FROM gaiadr3.astrophysical_parameters WHERE source_id={GAIA3}", ESA),
]:
    try:
        g = tap(q, url=url, timeout=600)
        r = g.iloc[0].dropna()
        keep = [k for k in r.index if any(s in k for s in ('parallax', 'pm', 'radial', 'rv', 'ruwe', 'ipd', 'vbroad', 'halpha', 'classprob', 'classlabel', 'non_single', 'phot_g_mean_mag', 'bp_rp', 'vari', 'activity', 'emission', 'teff', 'logg'))]
        print(r[keep].to_string())
    except Exception as e:
        print(str(e)[:600])
# comoving companions within 30 arcmin
g = tap(f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, radial_velocity, ruwe FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},1.0)) AND parallax BETWEEN 5.6 AND 6.4 AND pmra BETWEEN -14.5 AND -8.5 AND pmdec BETWEEN 26.5 AND 32.5", url=ESA, timeout=900)
g['sep_arcmin'] = np.hypot((g.ra - RA) * np.cos(np.radians(DEC)), g.dec - DEC) * 60
print('comoving (dpm<3 mas/yr, dplx<0.4) within 1 deg:'); print(g.sort_values('sep_arcmin').head(12).round(3).to_string(index=False))
