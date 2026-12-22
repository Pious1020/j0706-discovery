"""Same TESS extraction for the target and for other stars in the cutout."""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from net import tap
from common import RA, DEC

g = tap("SELECT source_id, ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaia_dr3.gaia_source "
        f"WHERE q3c_radial_query(ra,dec,{RA},{DEC},0.035)='t' AND phot_g_mean_mag < 16.6", timeout=300)
g['sep'] = np.hypot((g.ra - RA) * np.cos(np.radians(DEC)), g.dec - DEC) * 3600
print(g.sort_values('sep').round(2).to_string(index=False))


def extract(sec_file, stars):
    with fits.open(sec_file) as h:
        t = np.asarray(h[1].data['TIME'], float); cube = np.asarray(h[1].data['FLUX'], float); q = np.asarray(h[1].data['QUALITY'])
        w = WCS(h[2].header)
    good = np.isfinite(t) & (q == 0) & np.isfinite(cube).all((1, 2))
    t, cube = t[good], cube[good]
    med = np.median(cube, 0)
    bgm = med < np.percentile(med, 30)
    bg = np.median(cube[:, bgm], 1)
    sub = cube - bg[:, None, None]
    yy, xx = np.mgrid[0:cube.shape[1], 0:cube.shape[2]]
    gaps = np.r_[0, np.where(np.diff(t) > 0.2)[0] + 1, len(t)]
    res = {}
    for name, ra, dec in stars:
        x, y = w.world_to_pixel_values(ra, dec)
        x, y = float(x), float(y)
        if not (1 <= x <= cube.shape[2] - 2 and 1 <= y <= cube.shape[1] - 2):
            continue
        ap = ((xx - x) ** 2 + (yy - y) ** 2) <= 1.6 ** 2
        flux = sub[:, ap].sum(1)
        f0 = np.median(flux)
        if f0 < 20:
            continue
        rel = flux / f0 - 1
        bgr = (bg - np.median(bg)) / f0
        r = np.full(len(t), np.nan)
        for a, b in zip(gaps[:-1], gaps[1:]):
            if b - a < 100:
                continue
            A = np.stack([np.ones(b - a), t[a:b] - t[a:b].mean(), bgr[a:b]], 1)
            m = np.ones(b - a, bool)
            for it in range(4):
                c, *_ = np.linalg.lstsq(A[m], rel[a:b][m], rcond=None)
                e = rel[a:b] - A @ c
                m = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e)))
            r[a:b] = e
        res[name] = (t, r, f0)
    return res


stars = [('target', RA, DEC)]
for x in g[g.sep > 45].sort_values('sep').itertuples():
    stars.append((f'G{x.g:.1f}_{x.sep:.0f}as', x.ra, x.dec))
files = sorted(glob.glob('../data/tess/*.fits'), key=lambda f: int(f.split('tess-s')[1][:4]))
show = {}
stat = []
for f in files:
    sec = int(f.split('tess-s')[1][:4])
    R = extract(f, stars)
    for name, (t, r, f0) in R.items():
        k = np.isfinite(r)
        if k.sum() < 100:
            continue
        # scatter of 0.25-day bins: variability on hour-to-day timescales
        b = pd.DataFrame(dict(t=t[k], r=r[k])).groupby((t[k] * 4).astype(int)).r.median()
        stat.append(dict(sector=sec, star=name, flux=round(float(f0)), binned_sd=round(float(1.48 * np.median(np.abs(b - b.median()))), 4),
                         p95=round(float(np.percentile(b, 97.5) - np.percentile(b, 2.5)), 4)))
    if sec in (6, 33, 35, 62):
        show[sec] = R
s = pd.DataFrame(stat)
s.to_csv('../out/tess_comparison.csv', index=False)
print(s.pivot_table(index='star', columns='sector', values='p95').round(3).to_string())
names = list(show[33])[:4]
fig, ax = plt.subplots(len(names), len(show), figsize=(5 * len(show), 2.0 * len(names)), squeeze=False)
for j, sec in enumerate(show):
    for i, name in enumerate(names):
        a = ax[i][j]
        if name in show[sec]:
            t, r, f0 = show[sec][name]
            k = np.isfinite(r)
            b = pd.DataFrame(dict(t=t[k], r=r[k])).groupby((t[k] * 8).astype(int)).median()
            a.plot(b.t, b.r, 'k.', ms=2)
        a.set_ylim(-0.12, 0.12); a.set_title(f'{name} S{sec}', fontsize=8)
fig.tight_layout(); fig.savefig('../out/tess_comp.png', dpi=80)
