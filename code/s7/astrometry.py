"""Does the photocentre move when the new blue light appears? 5-parameter along-scan fit on Gaia DR4
epoch astrometry plus an offset term proportional to the new-light fraction."""
import numpy as np, pandas as pd

d = pd.read_csv('../data/gaia_dr4_epoch_astrometry.csv')


def arr(s):
    return np.array([float(x) if x.strip() not in ('NaN', '', 'null') else np.nan for x in str(s).strip('()').split(',')])


def bools(s):
    return np.array([x.strip() == 'true' for x in str(s).strip('()').split(',')])


print('ra0 spread (mas)', np.ptp(d.ra0) * 3.6e6 * np.cos(np.radians(-50.96)), 'dec0 spread', np.ptp(d.dec0) * 3.6e6)
ra_ref, de_ref = d.ra0.median(), d.dec0.median()
rows = []
for r in d.itertuples():
    eta = arr(r.centroid_pos_al); err = arr(r.centroid_pos_error_al); ok = bools(r.used_by_agis_al)
    psi = np.radians(arr(r.scan_pos_angle)); t = arr(r.obs_time_tcb) * 1e-9 / 86400 + 55197.0
    da = (r.ra0 - ra_ref) * np.cos(np.radians(de_ref)) * 3.6e6; dd = (r.dec0 - de_ref) * 3.6e6
    for k in range(len(eta)):
        if ok[k] and np.isfinite(eta[k]) and np.isfinite(err[k]):
            rows.append((r.transit_id, t[k], eta[k] + da * np.sin(psi[k]) + dd * np.cos(psi[k]), err[k], psi[k], r.parallax_factor_al))
o = pd.DataFrame(rows, columns=['transit', 'mjd', 'eta', 'err', 'psi', 'fpar'])
g = pd.read_csv('../out/gaia_epoch_clean.csv')[['g_mjd', 'g_mag']]
Gq = g[g.g_mjd < 58578].g_mag.median()
# new-light fraction of the total G flux at each transit (only after onset)
gm = np.interp(o.mjd, g.g_mjd, g.g_mag)
o['f'] = np.where(o.mjd > 58620, np.clip(1 - 10 ** (0.4 * (gm - Gq)), 0, None), 0.0)
T = (o.mjd - 57936.875) / 365.25
A0 = np.stack([np.sin(o.psi), np.cos(o.psi), T * np.sin(o.psi), T * np.cos(o.psi), o.fpar], 1)
A1 = np.column_stack([A0, o.f * np.sin(o.psi), o.f * np.cos(o.psi)])
# per-transit jitter (attitude) added in quadrature so that chi2/dof ~ 1
jit = 0.0
for it in range(30):
    w = 1 / np.hypot(o.err, jit)
    c, *_ = np.linalg.lstsq(A0 * w.values[:, None], o.eta.values * w.values, rcond=None)
    res = o.eta - A0 @ c
    tr = pd.DataFrame(dict(t=o.transit, r=res, w=w ** 2)).groupby('t').apply(lambda x: np.sum(x.r * x.w) / x.w.sum(), include_groups=False)
    jit_new = max(0.0, np.sqrt(max(np.median(tr ** 2) / 0.455 - np.median(o.err) ** 2 / 9, 0)))
    if abs(jit_new - jit) < 1e-3:
        break
    jit = jit_new
# transit-averaged fit (one point per transit, errors include transit jitter)
grp = o.groupby('transit')
t = pd.DataFrame(dict(mjd=grp.mjd.mean(), psi=grp.psi.mean(), fpar=grp.fpar.first(), f=grp.f.mean(),
                      eta=grp.apply(lambda x: np.sum(x.eta / x.err ** 2) / np.sum(1 / x.err ** 2), include_groups=False),
                      e=grp.err.apply(lambda e: 1 / np.sqrt(np.sum(1 / e ** 2))))).reset_index()
T = (t.mjd - 57936.875) / 365.25
A0 = np.stack([np.sin(t.psi), np.cos(t.psi), T * np.sin(t.psi), T * np.cos(t.psi), t.fpar], 1)
A1 = np.column_stack([A0, t.f * np.sin(t.psi), t.f * np.cos(t.psi)])
sig = np.hypot(t.e, jit)
for it in range(20):
    w = 1 / sig
    c0, *_ = np.linalg.lstsq(A0 * w.values[:, None], t.eta.values * w.values, rcond=None)
    r0 = t.eta - A0 @ c0
    good = np.abs(r0) < 5 * sig
    chi = np.sum((r0[good] / sig[good]) ** 2) / (good.sum() - 5)
    sig = sig * np.sqrt(max(chi, 0.2))
    if abs(chi - 1) < 0.02: break
w = (1 / sig)[good]
for name, A in (('5 par', A0), ('5 par + offset of new light', A1)):
    X = A[good.values] * w.values[:, None]; y = t.eta.values[good.values] * w.values
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    cov = np.linalg.inv(X.T @ X)
    chi2 = np.sum((y - X @ c) ** 2)
    print(f'{name}: n transits {good.sum()} chi2 {chi2:.1f} dof {good.sum() - len(c)} parallax {c[4]:.3f} (rel.)', end='')
    if len(c) == 7:
        e = np.sqrt(np.diag(cov))
        print(f' | new-light offset (dRA*, dDec) = ({c[5]:+.2f} +- {e[5]:.2f}, {c[6]:+.2f} +- {e[6]:.2f}) mas')
        print('   95%% upper limit on the offset: %.1f mas = %.2f au at 166.9 pc' % (np.hypot(c[5], c[6]) + 2 * np.hypot(e[5], e[6]) / np.sqrt(2), (np.hypot(c[5], c[6]) + 2 * np.hypot(e[5], e[6]) / np.sqrt(2)) * 0.1669))
    else:
        print()
print('jitter', round(jit, 3), 'median transit sigma', round(float(np.median(sig)), 3), 'mas; transits with new light', int((t.f > 0.02).sum()), 'mean f', round(float(t.f[t.f > 0.02].mean()), 3))
