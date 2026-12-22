"""Gaia DR4 epoch photometry G, BP, RP through the event."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = pd.read_csv('../data/gaia_dr4_epoch.csv')
for b in ('g', 'bp', 'rp'):
    d[b + '_mjd'] = d[b + '_obs_time'] + 55197.0
d = d.sort_values('g_mjd')
print('transits', len(d), 'MJD', round(d.g_mjd.min(), 1), '-', round(d.g_mjd.max(), 1))
onset = (58578, 58786)
periods = [('quiet 2014.6-2019.3', d.g_mjd < onset[0]), ('gap (onset window)', (d.g_mjd >= onset[0]) & (d.g_mjd < onset[1])), ('after onset', d.g_mjd >= onset[1])]
for lab, m in periods:
    x = d[m]
    out = [lab, len(x)]
    for b in ('g', 'bp', 'rp'):
        v = x[b + '_mag'].dropna()
        if len(v) > 3:
            med = v.median(); s = 1.48 * (v - med).abs().median()
            out.append(f'{b.upper()} {med:.4f} sd {s:.4f} n {len(v)} p2.5 {np.percentile(v, 2.5):.3f} p97.5 {np.percentile(v, 97.5):.3f}')
    print(' | '.join(map(str, out)))
# yearly medians
d['half'] = (d.g_mjd // 182.6).astype(int)
t = d.groupby('half').agg(mjd=('g_mjd', 'median'), n=('g_mag', 'size'), G=('g_mag', 'median'), BP=('bp_mag', 'median'), RP=('rp_mag', 'median'),
                          Gsd=('g_mag', lambda v: 1.48 * (v - v.median()).abs().median()))
print(t.round(4).to_string(index=False))
fig, ax = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
yr = lambda m: 2000 + (m - 51544.5) / 365.25
for a, b, c in zip(ax, ('g', 'bp', 'rp'), ('k', 'C0', 'C3')):
    a.plot(yr(d[b + '_mjd']), d[b + '_mag'], '.', color=c, ms=3)
    med = d[b + '_mag'].median()
    a.set_ylim(med + (0.6 if b == 'bp' else 0.15), med - (0.6 if b == 'bp' else 0.15))
    a.set_ylabel(b.upper())
    a.axvspan(yr(onset[0]), yr(onset[1]), color='orange', alpha=0.2)
ax[0].set_title('Gaia DR4 epoch photometry (shaded: IR onset window)')
fig.tight_layout(); fig.savefig('../out/gaia_lc.png', dpi=100)
d.to_csv('../out/gaia_epoch_clean.csv', index=False)
