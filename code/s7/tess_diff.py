"""Where on the sky does the TESS variability come from? Burst-minus-dip difference images."""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from common import RA, DEC

nb = {'target': (RA, DEC), 'G16.6 40as': (106.71, -50.97)}
from net import tap, ESA
g = tap("SELECT source_id, ra, dec FROM gaiadr3.gaia_source WHERE source_id = 5504778292440152832", url=ESA, timeout=600)
if len(g):
    nb['G16.6 40as'] = (float(g.ra.iloc[0]), float(g.dec.iloc[0]))
fig, ax = plt.subplots(2, 3, figsize=(12, 7))
for row, sec in enumerate((33, 35)):
    f = [x for x in glob.glob('../data/tess/*.fits') if f'-s{sec:04d}-' in x][0]
    with fits.open(f) as h:
        t = np.asarray(h[1].data['TIME'], float); cube = np.asarray(h[1].data['FLUX'], float); q = np.asarray(h[1].data['QUALITY'])
        w = WCS(h[2].header)
    good = np.isfinite(t) & (q == 0) & np.isfinite(cube).all((1, 2))
    t, cube = t[good], cube[good]
    med = np.median(cube, 0)
    bgm = med < np.percentile(med, 30)
    bg = np.median(cube[:, bgm], 1)
    sub = cube - bg[:, None, None]
    x0, y0 = [float(v) for v in w.world_to_pixel_values(RA, DEC)]
    yy, xx = np.mgrid[0:cube.shape[1], 0:cube.shape[2]]
    ap = ((xx - x0) ** 2 + (yy - y0) ** 2) <= 1.6 ** 2
    lc = sub[:, ap].sum(1)
    # remove the slow trend per orbit so that only day-scale changes remain
    gaps = np.r_[0, np.where(np.diff(t) > 0.2)[0] + 1, len(t)]
    res = np.zeros(len(t)); detr = sub.copy()
    for a, b in zip(gaps[:-1], gaps[1:]):
        A = np.stack([np.ones(b - a), t[a:b] - t[a:b].mean()], 1)
        c, *_ = np.linalg.lstsq(A, lc[a:b], rcond=None); res[a:b] = lc[a:b] - A @ c
        cp, *_ = np.linalg.lstsq(A, sub[a:b].reshape(b - a, -1), rcond=None)
        detr[a:b] = sub[a:b] - (A @ cp).reshape(sub[a:b].shape)
    hi = res > np.percentile(res, 90); lo = res < np.percentile(res, 10)
    diff = detr[hi].mean(0) - detr[lo].mean(0)
    # flux-weighted centroid of the positive difference within 3 px of the target
    reg = ((xx - x0) ** 2 + (yy - y0) ** 2) <= 3 ** 2
    wgt = np.clip(diff, 0, None) * reg * (diff > 0.25 * diff[reg].max())
    cx, cy = (xx * wgt).sum() / wgt.sum(), (yy * wgt).sum() / wgt.sum()
    pk = np.unravel_index(np.argmax(np.where(reg, diff, -np.inf)), diff.shape)
    print(f'sector {sec}: target pixel ({x0:.2f},{y0:.2f}); difference centroid ({cx:.2f},{cy:.2f}) offset {np.hypot(cx - x0, cy - y0) * 21:.1f} arcsec; peak pixel ({pk[1]},{pk[0]})')
    for k, (ra, de) in nb.items():
        x, y = [float(v) for v in w.world_to_pixel_values(ra, de)]
        print(f'     {k}: pixel ({x:.2f},{y:.2f}), {np.hypot(cx - x, cy - y) * 21:.1f} arcsec from the difference centroid')
    for j, (img, title) in enumerate(((med - np.median(bg), 'median image'), (diff, 'high minus low'))):
        a = ax[row][j]; a.imshow(img, origin='lower', cmap='viridis'); a.set_title(f'S{sec} {title}', fontsize=9)
        for k, (ra, de) in nb.items():
            x, y = [float(v) for v in w.world_to_pixel_values(ra, de)]
            a.plot(x, y, 'r+' if k == 'target' else 'wx', ms=10)
    b = pd.DataFrame(dict(t=t, r=res / np.median(lc))).groupby((t * 8).astype(int)).median()
    ax[row][2].plot(b.t, b.r, 'k.', ms=2); ax[row][2].set_title(f'S{sec} light curve', fontsize=9)
fig.tight_layout(); fig.savefig('../out/tess_diff.png', dpi=80)
