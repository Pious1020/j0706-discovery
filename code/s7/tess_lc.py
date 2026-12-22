"""Aperture photometry from TESScut cutouts; rotation periods per sector; neighbours as check."""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from common import RA, DEC

out, fig_rows = [], []
files = sorted(glob.glob('../data/tess/*.fits'), key=lambda f: int(f.split('tess-s')[1][:4]))
series = {}
for f in files:
    sec = int(f.split('tess-s')[1][:4])
    with fits.open(f) as h:
        t = np.asarray(h[1].data['TIME'], float); cube = np.asarray(h[1].data['FLUX'], float); q = np.asarray(h[1].data['QUALITY'])
        w = WCS(h[2].header)
        cam = f
    x, y = w.world_to_pixel_values(RA, DEC)
    xi, yi = int(round(float(x))), int(round(float(y)))
    good = np.isfinite(t) & (q == 0) & np.isfinite(cube).all((1, 2))
    t, cube = t[good], cube[good]
    med = np.median(cube, 0)
    # background: faintest 40% of pixels
    bgm = med < np.percentile(med, 40)
    bg = np.median(cube[:, bgm], 1)
    sub = cube - bg[:, None, None]
    yy, xx = np.mgrid[0:cube.shape[1], 0:cube.shape[2]]
    ap = ((xx - float(x)) ** 2 + (yy - float(y)) ** 2) <= 1.6 ** 2
    flux = sub[:, ap].sum(1)
    f0 = np.median(flux)
    rel = flux / f0 - 1
    bgrel = (bg - np.median(bg)) / max(f0, 1)
    # remove a linear trend in each half-orbit segment, and regress against the background
    gaps = np.r_[0, np.where(np.diff(t) > 0.2)[0] + 1, len(t)]
    res = np.full(len(t), np.nan)
    for a, b in zip(gaps[:-1], gaps[1:]):
        if b - a < 100:
            continue
        A = np.stack([np.ones(b - a), t[a:b] - t[a:b].mean(), bgrel[a:b]], 1)
        m = np.ones(b - a, bool)
        for it in range(4):
            c, *_ = np.linalg.lstsq(A[m], rel[a:b][m], rcond=None)
            r = rel[a:b] - A @ c
            m = np.abs(r - np.median(r)) < 4 * 1.48 * np.median(np.abs(r - np.median(r)))
        res[a:b] = r
    k = np.isfinite(res)
    t, res = t[k], res[k]
    s = 1.48 * np.median(np.abs(res - np.median(res)))
    k = np.abs(res) < 6 * s
    freq = np.linspace(1 / 13.0, 12.0, 30000)
    ls = LombScargle(t[k], res[k]); p = ls.power(freq)
    i = int(np.argmax(p)); per = 1 / freq[i]
    model = ls.model(t[k], freq[i])
    amp = (model.max() - model.min()) / 2
    order = np.argsort(p)[::-1]
    alts = []
    for j in order:
        if all(abs(freq[j] - f1) > 0.1 for f1 in alts):
            alts.append(freq[j])
        if len(alts) == 3:
            break
    # flares: excursions > 5 sigma on 2 consecutive cadences
    hi = res > 5 * s
    nfl = int(np.sum(hi[1:] & hi[:-1] & ~np.r_[False, hi[:-2]] if len(hi) > 2 else 0))
    out.append(dict(sector=sec, btjd0=round(float(t[0]), 1), mjd0=round(float(t[0]) + 56999.5, 1), npts=int(k.sum()), rms=round(float(s), 4),
                    P_best=round(float(per), 3), power=round(float(p[i]), 3), semiamp=round(float(amp), 4),
                    P2=round(float(1 / alts[1]), 3), P3=round(float(1 / alts[2]), 3), flares=nfl, x=round(float(x), 1), y=round(float(y), 1), flux=round(float(f0), 1)))
    series[sec] = (t, res, freq, p)
tab = pd.DataFrame(out)
tab.to_csv('../out/tess_periods.csv', index=False)
print(tab.to_string(index=False))
n = len(series)
fig, ax = plt.subplots(n, 2, figsize=(14, 1.9 * n), squeeze=False, gridspec_kw=dict(width_ratios=[3, 1]))
for row, (sec, (t, res, freq, p)) in enumerate(series.items()):
    ax[row][0].plot(t, res, '.', ms=1, alpha=0.4)
    b = pd.DataFrame(dict(t=t, r=res)).groupby((t * 6).astype(int)).median()
    ax[row][0].plot(b.t, b.r, 'k.', ms=2)
    ax[row][0].set_ylim(-4 * np.std(res), 4 * np.std(res)); ax[row][0].set_title(f'sector {sec}', fontsize=8)
    ax[row][1].plot(1 / freq, p, lw=0.7); ax[row][1].set_xlim(0, 8); ax[row][1].axvline(2.49, color='r', lw=0.5)
fig.tight_layout(); fig.savefig('../out/tess.png', dpi=80)
