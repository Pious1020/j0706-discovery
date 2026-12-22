"""Periodicity of the intra-visit IR flicker (visit means removed)."""
import numpy as np, pandas as pd
from astropy.timeseries import LombScargle
exec(open('lc_analysis.py').read().split("tgt = clean")[0])
d = clean(pd.read_csv('../../data/cand/J070648_neowise.csv')).sort_values('mjd')
d['vis'] = (d.mjd.diff() > 30).cumsum()
d = d.dropna(subset=['w1mpro', 'w2mpro'])
for b in ('w1', 'w2'):
    f = flux(d[b + 'mpro'], b); d['f' + b] = f / f.groupby(d.vis).transform('mean') - 1
d['y'] = (d.fw1 + d.fw2) / 2
freq = np.linspace(0.08, 3.0, 60000)
for phase, g in [('quiet', d[d.mjd < 58700]), ('bright', d[d.mjd > 58700]), ('2019-21', d[(d.mjd > 58700) & (d.mjd < 59600)]),
                 ('2022-24', d[d.mjd > 59600])]:
    ls = LombScargle(g.mjd, g.y); p = ls.power(freq)
    best = []
    for k in np.argsort(p)[::-1]:
        if all(abs(freq[k] - f0) > 0.04 for f0, _ in best): best.append((freq[k], p[k]))
        if len(best) == 4: break
    print(f'{phase:8s} n={len(g)} rms={g.y.std():.4f} peaks (period d, power): {[(round(1/f, 3), round(float(q), 3)) for f, q in best]} FAP {ls.false_alarm_probability(p.max(), method="baluev"):.2g}')
# per-visit fit with a single sinusoid of common period: fraction of variance explained
P = np.linspace(0.8, 6.0, 2000)
chi = []
g = d[d.mjd > 58700]
for per in P:
    tot = 0
    for _, v in g.groupby('vis'):
        ph = 2 * np.pi * v.mjd.values / per
        A = np.stack([np.ones(len(v)), np.sin(ph), np.cos(ph)], 1)
        coef, *_ = np.linalg.lstsq(A, v.y.values, rcond=None)
        tot += np.sum((v.y.values - A @ coef) ** 2)
    chi.append(tot)
chi = np.array(chi)
k = np.argmin(chi)
var = np.sum(g.y.values ** 2)
print('common period with free phase/amplitude per visit: P = %.3f d, variance explained %.2f' % (P[k], 1 - chi[k] / var))
for x in np.argsort(chi)[:200:50]:
    print('   alt', round(float(P[x]), 3), round(float(1 - chi[x] / var), 2))

# visit bootstrap and leave-one-visit-out of the common period (weighted chi2)
for b in ('w1', 'w2'):
    d['F' + b] = flux(d[b + 'mpro'], b); d['E' + b] = d['F' + b] * np.hypot(d[b + 'sigmpro'], 0.015) / 1.0857
g = d[d.mjd > 58700]
P = np.linspace(1.5, 4.0, 2501)
per_visit = {}
for k, v in g.groupby('vis'):
    X = np.zeros(len(P))
    for i, p in enumerate(P):
        ph = 2 * np.pi * v.mjd.values / p
        A = np.stack([np.ones(len(v)), np.sin(ph), np.cos(ph)], 1)
        for b in ('w1', 'w2'):
            W = 1 / v['E' + b].values
            c, *_ = np.linalg.lstsq(A * W[:, None], v['F' + b].values * W, rcond=None)
            X[i] += np.sum(((v['F' + b].values - A @ c) * W) ** 2)
    per_visit[k] = X
M = np.array(list(per_visit.values()))
rng = np.random.default_rng(0)
boot = [P[M[rng.integers(0, len(M), len(M))].sum(0).argmin()] for _ in range(2000)]
loo = [P[np.delete(M, i, 0).sum(0).argmin()] for i in range(len(M))]
print('bootstrap over visits: P median %.3f, 68%% %.3f-%.3f, 95%% %.3f-%.3f, fraction below 2.33: %.4f' % (
    np.median(boot), *np.percentile(boot, [16, 84, 2.5, 97.5]), np.mean(np.array(boot) < 2.33)))
print('leave-one-visit-out range %.3f-%.3f' % (min(loo), max(loo)))
