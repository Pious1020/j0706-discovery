"""Stack Gaia DR4 epoch RVS spectra (846-870 nm) before and after the onset: Ca II triplet."""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

g = pd.read_csv('../out/gaia_epoch_clean.csv')[['transit_id', 'g_mjd']]
times = dict(zip(g.transit_id.astype(np.int64), g.g_mjd))
files = glob.glob('../data/rvs/EPOCH_SPECTRUM_RVS_*.csv')
rows = []
grid = np.arange(846.2, 869.8, 0.025)
for f in files:
    d = pd.read_csv(f)
    tid = int(d.transit_id.iloc[0])
    t = times.get(tid, np.nan)
    ok = np.isfinite(d.flux) & np.isfinite(d.flux_error) & (d.flux_error > 0)
    fl = np.interp(grid, d.wavelength[ok], d.flux[ok], left=np.nan, right=np.nan)
    er = np.interp(grid, d.wavelength[ok], d.flux_error[ok], left=np.nan, right=np.nan)
    rows.append((t, tid, fl, er))
mj = np.array([r[0] for r in rows]); F = np.array([r[2] for r in rows]); E = np.array([r[3] for r in rows])
print('spectra', len(rows), 'with time', np.isfinite(mj).sum(), 'quiet', (mj < 58578).sum(), 'after onset', (mj > 58640).sum(), [round(x) for x in sorted(mj[mj > 58640])])
print('median flux level', round(float(np.nanmedian(F)), 2), 'median error', round(float(np.nanmedian(E)), 2))


def stack(sel):
    f, e = F[sel], E[sel]
    # normalise each spectrum by its median continuum
    c = np.nanmedian(f, 1)[:, None]
    f, e = f / c, e / c
    w = 1 / e ** 2
    w[~np.isfinite(f)] = 0; f = np.nan_to_num(f)
    m = (f * w).sum(0) / w.sum(0)
    s = 1 / np.sqrt(w.sum(0))
    return m, s


q = mj < 58578; a = mj > 58640
mq, sq = stack(q); ma, sa = stack(a)


def smooth(x, n=9):
    return np.convolve(x, np.ones(n) / n, mode='same')


lines = {'Ca II 8500': 850.04, 'Ca II 8544': 854.44, 'Ca II 8664': 866.45}
rv = 25.7
for name, l0 in lines.items():
    l = l0 * (1 + rv / 2.998e5)
    core = (np.abs(grid - l) < 0.12); side = (np.abs(grid - l) > 0.35) & (np.abs(grid - l) < 1.0)
    for lab, m, s in (('quiet', mq, sq), ('after', ma, sa)):
        cont = np.nanmedian(m[side])
        ew = np.nansum(1 - m[np.abs(grid - l) < 0.25] / cont) * 0.025 * 10      # Angstrom; positive = absorption
        eew = np.sqrt(np.nansum((s[np.abs(grid - l) < 0.25] / cont) ** 2)) * 0.025 * 10
        print(f'{name} {lab:6s}: core/continuum {np.nanmean(m[core]) / cont:.3f} +- {np.sqrt(np.nansum(s[core]**2)) / core.sum() / cont:.3f} | EW(+absorption) {ew:+.2f} +- {eew:.2f} A')
fig, ax = plt.subplots(3, 1, figsize=(13, 9))
ax[0].plot(grid, smooth(mq), 'k', lw=0.7, label=f'quiet ({q.sum()} transits)'); ax[0].plot(grid, smooth(ma), 'r', lw=0.7, label=f'after onset ({a.sum()})'); ax[0].legend()
ax[1].plot(grid, smooth(ma - mq), 'm', lw=0.7); ax[1].set_title('after - quiet')
for j, (name, l0) in enumerate(lines.items()):
    l = l0 * (1 + rv / 2.998e5)
    for a_ in ax[:2]:
        a_.axvline(l, color='0.6', lw=0.5)
s = (grid > 853.2) & (grid < 855.8)
ax[2].errorbar(grid[s], smooth(mq)[s], smooth(sq)[s] / 3, color='k', lw=0.8, label='quiet'); ax[2].errorbar(grid[s], smooth(ma)[s], smooth(sa)[s] / 3, color='r', lw=0.8, label='after'); ax[2].set_title('Ca II 854.4'); ax[2].legend()
fig.tight_layout(); fig.savefig('../out/rvs.png', dpi=90)
np.savetxt('../out/rvs_stack.csv', np.c_[grid, mq, sq, ma, sa], delimiter=',', header='nm,quiet,e_quiet,after,e_after')

# matched filter for the triplet as a function of velocity (blind to where the star is)
d = ma - mq; se = np.hypot(sa, sq)
w = 1 / se ** 2
for sig_kms in (40, 80):
    v = np.arange(-600, 601, 5.0); amp = np.zeros_like(v); snr = np.zeros_like(v)
    for i, vv in enumerate(v):
        T = np.zeros_like(grid)
        for l0, rel in ((850.04, 0.6), (854.44, 1.0), (866.45, 0.8)):
            l = l0 * (1 + vv / 2.998e5); sl = l0 * sig_kms / 2.998e5
            T += rel * np.exp(-0.5 * ((grid - l) / sl) ** 2)
        # continuum-subtracted template
        A = np.stack([T, np.ones_like(grid)], 1)
        X = A * np.sqrt(w)[:, None]; y = d * np.sqrt(w)
        cov = np.linalg.inv(X.T @ X); c = cov @ X.T @ y
        amp[i] = c[0]; snr[i] = c[0] / np.sqrt(cov[0, 0])
    k = np.argmax(snr)
    at_star = snr[np.argmin(np.abs(v - rv))]
    print(f'width {sig_kms} km/s: best velocity {v[k]:+.0f} km/s, S/N {snr[k]:.2f}; S/N at the stellar velocity (+26) {at_star:.2f}; fraction of |v|>150 trials above that: {np.mean(snr[np.abs(v-rv)>150] >= at_star):.3f}')
