"""Stack Gaia DR4 epoch BP/RP spectra before and after the onset (pseudo-wavelength space)."""
import numpy as np, pandas as pd, ast, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = pd.read_csv('../data/gaia_dr4_epoch_xp.csv')


def arr(s):
    if not isinstance(s, str):
        return None
    return np.array([np.nan if x.strip() in ('NaN', '') else float(x) for x in s.strip('()').split(',')])


res = {}
for arm in ('bp', 'rp'):
    grid = np.arange(1.0, 58.5, 0.5)
    rows = []
    for r in d.itertuples():
        w = arr(getattr(r, f'{arm}_pseudo_wavelength')); f = arr(getattr(r, f'{arm}_flux'))
        t = getattr(r, f'{arm}_obs_time')
        if w is None or f is None or not np.isfinite(t):
            continue
        o = np.argsort(w)
        fi = np.interp(grid, w[o], f[o], left=np.nan, right=np.nan)
        rows.append((t + 55197.0, fi))
    mj = np.array([a for a, _ in rows]); F = np.array([b for _, b in rows])
    q = mj < 58600; a = mj > 58660
    res[arm] = (grid, mj, F, q, a)
    print(arm, 'transits', len(mj), 'quiet', q.sum(), 'after onset', a.sum(), 'after-onset dates', [round(x) for x in mj[a]])

fig, ax = plt.subplots(3, 2, figsize=(14, 10))
for j, arm in enumerate(('bp', 'rp')):
    grid, mj, F, q, a = res[arm]
    mq = np.nanmedian(F[q], 0); ma = np.nanmedian(F[a], 0)
    sq = 1.48 * np.nanmedian(np.abs(F[q] - mq), 0)
    ax[0][j].plot(grid, mq, 'k', label=f'quiet (n={q.sum()})'); ax[0][j].plot(grid, ma, 'r', label=f'after onset (n={a.sum()})')
    ax[0][j].set_title(arm.upper()); ax[0][j].legend()
    ax[1][j].errorbar(grid, ma - mq, sq / np.sqrt(max(a.sum(), 1)), fmt='k.'); ax[1][j].axhline(0, color='0.5'); ax[1][j].set_title('after - quiet')
    last = F[mj > 58780]
    if len(last):
        ax[2][j].plot(grid, np.nanmedian(last, 0) - mq, 'm', label='2019-11/12 minus quiet'); ax[2][j].axhline(0, color='0.5'); ax[2][j].legend()
    print(arm, 'total flux ratio after/quiet %.3f' % (np.nansum(ma) / np.nansum(mq)))
fig.tight_layout(); fig.savefig('../out/gaia_xp.png', dpi=90)
