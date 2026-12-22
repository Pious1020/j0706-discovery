"""One-figure timeline: IR excess, optical colour-bands, TESS scatter."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
yr = lambda m: 2000 + (np.asarray(m) - 51544.5) / 365.25
v = pd.read_csv('../out/neowise_visits.csv'); g = pd.read_csv('../out/gaia_epoch_clean.csv')
t = pd.read_csv('../out/tess_comparison.csv'); tp = pd.read_csv('../out/tess_periods.csv')
sm = pd.read_csv('../data/skymapper_dr4_epochs.csv')
sm['mjd'] = (pd.to_datetime(sm.image_id.astype(str).str[:14], format='%Y%m%d%H%M%S') - pd.Timestamp('1858-11-17')).dt.total_seconds() / 86400
fig, ax = plt.subplots(4, 1, figsize=(11, 11), sharex=True)
ax[0].errorbar(yr(v.visit_mjd), v.ex1_mJy, fmt='o-', color='C0', label='W1 (3.4 um)')
ax[0].errorbar(yr(v.visit_mjd), v.ex2_mJy, fmt='s-', color='C3', label='W2 (4.6 um)')
ax[0].set_ylabel('infrared excess (mJy)'); ax[0].legend(); ax[0].set_title('J070648.02-505750.0: quiet until mid-2019')
for band, col in (('g_mag', 'k'), ('bp_mag', 'C0'), ('rp_mag', 'C3')):
    d = g[band] - g.loc[g.g_mjd < 58578, band].median()
    ax[1].plot(yr(g.g_mjd), d, '.', color=col, ms=3, label=band.split('_')[0].upper())
ax[1].set_ylim(0.15, -0.6); ax[1].set_ylabel('Gaia change (mag)'); ax[1].legend(ncol=3)
for f, col, m in (('u', 'm', 'v'), ('g', 'g', 'o'), ('r', 'C3', 's'), ('i', 'C1', '^'), ('z', 'k', 'd')):
    s = sm[sm['filter'] == f]
    if not len(s):
        continue
    ref = s[s.mjd < 58578].mag_psf.median()
    if not np.isfinite(ref):
        continue
    ax[2].plot(yr(s.mjd), s.mag_psf - ref, m, color=col, label=f)
u = sm[sm['filter'] == 'u']
ax[2].annotate('u (2021): about 2.3 mag brighter than a normal M dwarf of this i magnitude', (2019.1, -0.33), fontsize=8, color='m')
ax[2].set_ylim(0.1, -0.4); ax[2].set_ylabel('SkyMapper change (mag)'); ax[2].legend(ncol=5, fontsize=8)
s = t[t.star == 'target'].merge(tp[['sector', 'mjd0']], on='sector'); c = t[t.star.str.startswith('G16.1')].merge(tp[['sector', 'mjd0']], on='sector')
ax[3].plot(yr(s.mjd0 + 12), s.p95, 'ko', label='target'); ax[3].plot(yr(c.mjd0 + 12), c.p95, 'x', color='0.5', label='same-brightness star')
ax[3].set_yscale('log'); ax[3].set_ylabel('TESS day-scale range'); ax[3].legend(); ax[3].set_xlabel('year')
for a in ax:
    a.axvspan(yr(58605), yr(58671), color='orange', alpha=0.35)
fig.tight_layout(); fig.savefig('../out/summary.png', dpi=100)
