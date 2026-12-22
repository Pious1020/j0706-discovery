"""Put the DR4 epoch spectra on a wavelength axis (GaiaXPy DR4 dispersion) and show the excess."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from gaiaxpy.core.dispersion_function import read_config_file
exec(open('gaia_xp.py').read().split("fig, ax")[0])
tab = read_config_file('dr4')
fig, ax = plt.subplots(2, 1, figsize=(13, 8))
lines = {'Ha': 656.3, 'Hb': 486.1, 'Hg': 434.0, 'Hd': 410.2, 'CaII H&K': 395.0, 'He I': 587.6, 'CaII 850': 854.2}
for j, arm in enumerate(('bp', 'rp')):
    grid, mj, F, q, a = res[arm]
    col = f'{arm}_pwl'
    t = tab.dropna(subset=[col]).sort_values(col)
    wl = np.interp(grid, t[col].values, t.wl_nm.values)
    mq = np.nanmedian(F[q], 0); ma = np.nanmedian(F[a], 0)
    sq = 1.48 * np.nanmedian(np.abs(F[q] - mq), 0) / np.sqrt(a.sum())
    r = (ma - mq) / np.where(mq > 2, mq, np.nan)
    ax[j].errorbar(wl, r, sq / np.where(mq > 2, mq, np.nan), fmt='k.-', lw=0.6)
    ax[j].axhline(0, color='0.6')
    for k, v in lines.items():
        if wl.min() < v < wl.max():
            ax[j].axvline(v, color='r', lw=0.6, alpha=0.6); ax[j].text(v, ax[j].get_ylim()[1] * 0.9, k, fontsize=8, rotation=90)
    ax[j].set_title(f'{arm.upper()}: (after onset - quiet) / quiet'); ax[j].set_xlabel('nm')
    out = pd.DataFrame(dict(wl_nm=wl, quiet=mq, after=ma, err=sq)).sort_values('wl_nm')
    out.to_csv(f'../out/xp_{arm}.csv', index=False)
    s = out[(out.quiet > 2)]
    print(arm); print(s[(s.wl_nm > 330) & (s.wl_nm < 1000)].assign(ratio=lambda x: (x.after / x.quiet - 1).round(2))[['wl_nm', 'quiet', 'after', 'ratio']].round(1).iloc[::2].to_string(index=False))
fig.tight_layout(); fig.savefig('../out/gaia_xp_wl.png', dpi=90)
