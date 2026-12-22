"""Per-visit NEOWISE photometry of J070648.02-505750.0 and control stars; excess colour
temperature and dust luminosity at every visit."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import RA, DEC, PLX, F0, LAM, PMRA, PMDEC

h, c, kb, sig = 6.626e-34, 2.998e8, 1.381e-23, 5.670e-8
LSTAR = 0.0254 * 3.828e26              # Gaia FLAME luminosity, W
d_m = 1000.0 / PLX * 3.0857e16
QUIET_END = 58700.0                     # first visit after this is bright


def clean(x, post=False):
    cc = x.cc_flags.astype(str).str.zfill(4)
    m = (x.qual_frame > 0) & (x.saa_sep > 0) & cc.str[:2].eq('00') & (x.moon_masked.astype(str).str.zfill(2) == '00')
    if 'qi_fact' in x:
        m &= x.qi_fact > 0
    return x[m]


def visits(d):
    d = d.sort_values('mjd')
    out = []
    for _, g in d.groupby((d.mjd.diff() > 30).cumsum()):
        row = dict(mjd=g.mjd.median(), t0=g.mjd.min(), t1=g.mjd.max(), nframes=len(g))
        for b in ('w1', 'w2'):
            v = g[[f'{b}mpro', f'{b}sigmpro']].dropna()
            if len(v) < 4:
                row[b] = row['e' + b] = row['chi_' + b] = np.nan
                continue
            med = v[f'{b}mpro'].median()
            mad = 1.4826 * (v[f'{b}mpro'] - med).abs().median()
            # clip 4-sigma outliers once
            keep = (v[f'{b}mpro'] - med).abs() < 4 * max(mad, v[f'{b}sigmpro'].median())
            w = 1 / v[f'{b}sigmpro'][keep].clip(0.01) ** 2
            mean = float(np.sum(w * v[f'{b}mpro'][keep]) / w.sum())
            sc = float(v[f'{b}mpro'][keep].std())
            row[b] = mean
            row['e' + b] = float(np.hypot(sc / np.sqrt(keep.sum()), 0.01))
            row['chi_' + b] = float(np.sqrt(np.mean(((v[f'{b}mpro'][keep] - mean) / v[f'{b}sigmpro'][keep]) ** 2)))
        out.append(row)
    return pd.DataFrame(out)


def flux(mag, band):
    return F0[band] * 1e3 * 10 ** (-0.4 * mag)          # mJy


def Bnu(lam, T):
    nu = c / lam
    return 2 * h * nu ** 3 / c ** 2 / np.expm1(h * nu / (kb * T))


TG = np.linspace(150, 4000, 7701)
RAT = Bnu(LAM['w2'], TG) / Bnu(LAM['w1'], TG)           # decreases with T


def dust(e1, e2):
    """Temperature (K), fractional luminosity and projected area from excess fluxes in mJy."""
    r = e2 / e1
    T = np.interp(r, RAT[::-1], TG[::-1])
    omega = e2 * 1e-29 / (np.pi * Bnu(LAM['w2'], T))     # F = pi B Omega_eff ; Omega_eff = area/d^2/pi
    area_over_d2 = e2 * 1e-29 / Bnu(LAM['w2'], T)        # solid angle subtended
    L = 4 * d_m ** 2 * area_over_d2 * sig * T ** 4       # isotropic thermal emitter
    area_au2 = area_over_d2 * d_m ** 2 / (1.496e11) ** 2
    return T, L / LSTAR, area_au2


tgt = clean(pd.read_csv('../../data/cand/J070648_neowise.csv'))
v = visits(tgt)
quiet = v[v.mjd < QUIET_END]
P = {b: float(np.average(quiet[b], weights=1 / quiet['e' + b] ** 2)) for b in ('w1', 'w2')}
S = {b: float(quiet[b].std()) for b in ('w1', 'w2')}
print('quiet photosphere W1 %.3f (visit scatter %.3f)  W2 %.3f (%.3f), %d quiet visits' % (P['w1'], S['w1'], P['w2'], S['w2'], len(quiet)))

rng = np.random.default_rng(3)
rows = []
for x in v.itertuples():
    e1 = flux(x.w1, 'w1') - flux(P['w1'], 'w1'); e2 = flux(x.w2, 'w2') - flux(P['w2'], 'w2')
    r = dict(visit_mjd=round(x.mjd, 2), date=pd.Timestamp('1858-11-17') + pd.to_timedelta(x.mjd, 'D'), nframes=x.nframes,
             W1=round(x.w1, 3), eW1=round(x.ew1, 3), W2=round(x.w2, 3), eW2=round(x.ew2, 3), ex1_mJy=round(e1, 3), ex2_mJy=round(e2, 3),
             chi1=round(x.chi_w1, 2), chi2=round(x.chi_w2, 2))
    if x.mjd > QUIET_END:
        f1 = flux(x.w1, 'w1'); f2 = flux(x.w2, 'w2')
        s1 = np.hypot(f1 * x.ew1 / 1.0857, flux(P['w1'], 'w1') * S['w1'] / 1.0857)
        s2 = np.hypot(f2 * x.ew2 / 1.0857, flux(P['w2'], 'w2') * S['w2'] / 1.0857)
        m1 = rng.normal(e1, s1, 4000); m2 = rng.normal(e2, s2, 4000)
        ok = (m1 > 0) & (m2 > 0)
        T, f, A = dust(e1, e2)
        Tm, fm, _ = dust(m1[ok], m2[ok])
        r.update(T_K=int(round(float(T))), eT=int(round(float(np.percentile(Tm, 84) - np.percentile(Tm, 16)) / 2)),
                 Ld_over_Ls=round(float(f), 4), eLd=round(float(np.percentile(fm, 84) - np.percentile(fm, 16)) / 2, 4), area_au2=float(f'{A:.3e}'))
    rows.append(r)
tab = pd.DataFrame(rows)
tab.to_csv('../out/neowise_visits.csv', index=False)
pd.set_option('display.width', 250)
print(tab.to_string(index=False))

# controls
nb = pd.read_csv('../data/neighbours_neowise.csv')
nbl = pd.read_csv('../data/neighbours.csv')
ctrl = []
series = {}
for i, g in nb.groupby('cntr_01'):
    vv = visits(clean(g))
    series[int(i)] = vv
    q = vv[vv.mjd < QUIET_END]; p = vv[vv.mjd > QUIET_END]
    ctrl.append(dict(star=int(i), source_id=int(nbl.source_id.iloc[int(i) - 1]), sep_arcsec=round(float(nbl.sep.iloc[int(i) - 1])),
                     W1=round(q.w1.mean(), 3), W2=round(q.w2.mean(), 3), dW1_post_minus_pre=round(p.w1.mean() - q.w1.mean(), 3),
                     dW2_post_minus_pre=round(p.w2.mean() - q.w2.mean(), 3), sd_W1=round(vv.w1.std(), 3), sd_W2=round(vv.w2.std(), 3)))
ctrl = pd.DataFrame(ctrl)
ctrl.to_csv('../out/control_stars.csv', index=False)
print(ctrl.to_string(index=False))
q = v[v.mjd < QUIET_END]; p = v[v.mjd > QUIET_END]
print('TARGET dW1 post-pre %.3f dW2 %.3f sd %.3f %.3f' % (p.w1.mean() - q.w1.mean(), p.w2.mean() - q.w2.mean(), v.w1.std(), v.w2.std()))

fig, ax = plt.subplots(4, 1, figsize=(11, 13), sharex=True)
yr = lambda m: 2000 + (m - 51544.5) / 365.25
ax[0].errorbar(yr(v.mjd), v.w1, v.ew1, fmt='o', color='C0', label='W1 target')
ax[0].errorbar(yr(v.mjd), v.w2, v.ew2, fmt='s', color='C3', label='W2 target')
for i, vv in series.items():
    if abs(vv.w1.mean() - 12.3) < 1.3:
        ax[0].plot(yr(vv.mjd), vv.w1, '-', color='0.6', lw=0.7)
ax[0].invert_yaxis(); ax[0].set_ylabel('mag'); ax[0].legend()
ax[0].set_title('J070648.02-505750.0, NEOWISE per visit (grey: comparison stars, W1)')
m = tab.T_K.notna()
tt = yr(tab.visit_mjd[m])
ax[1].plot(yr(tab.visit_mjd), tab.ex1_mJy, 'o-', color='C0', label='excess W1'); ax[1].plot(yr(tab.visit_mjd), tab.ex2_mJy, 's-', color='C3', label='excess W2')
ax[1].axhline(0, color='k', lw=0.5); ax[1].set_ylabel('excess (mJy)'); ax[1].legend()
ax[2].errorbar(tt, tab.T_K[m], tab.eT[m], fmt='ko'); ax[2].set_ylabel('blackbody T (K)')
ax[3].errorbar(tt, tab.Ld_over_Ls[m], tab.eLd[m], fmt='ko'); ax[3].set_ylabel('L_dust / L_star'); ax[3].set_xlabel('year')
fig.tight_layout(); fig.savefig('../out/neowise_lc.png', dpi=100)
