"""Box least squares on the pre-event TESS sectors: was a short-period planet transiting before 2019?"""
import numpy as np, pandas as pd
from astropy.timeseries import BoxLeastSquares
exec(open('tess_lc.py').read().replace("fig.savefig('../out/tess.png', dpi=80)", "").replace("tab.to_csv('../out/tess_periods.csv', index=False)", "").replace("print(tab.to_string(index=False))", ""))
T, Y = [], []
for sec in (6, 7, 8):
    t, r, freq, p = series[sec]
    ph = 2 * np.pi * t / 2.30
    A = np.stack([np.ones_like(t), np.sin(ph), np.cos(ph), np.sin(2 * ph), np.cos(2 * ph)], 1)
    c, *_ = np.linalg.lstsq(A, r, rcond=None); e = r - A @ c
    k = np.abs(e) < 5 * 1.48 * np.median(np.abs(e))
    T.append(t[k]); Y.append(e[k])
t = np.concatenate(T); y = np.concatenate(Y)
s = 1.48 * np.median(np.abs(y))
bls = BoxLeastSquares(t, y, dy=np.full(len(t), s))
periods = np.exp(np.linspace(np.log(0.5), np.log(8.0), 60000))
res = bls.power(periods, [0.03, 0.05, 0.08], objective='snr')
i = np.argmax(res.power)
print(f'points {len(t)}, rms {s:.4f}; best P {res.period[i]:.4f} d depth {res.depth[i]:.4f} dur {res.duration[i]:.2f} d S/N {res.power[i]:.1f}')
near = np.abs(res.period - 2.47) < 0.05
j = np.where(near)[0][np.argmax(res.power[near])]
print(f'near 2.47 d: P {res.period[j]:.4f} depth {res.depth[j]:.4f} S/N {res.power[j]:.1f}')
# injection: what depth would have been found at 1-4 d?
rng = np.random.default_rng(1)
for depth in (0.005, 0.01, 0.02):
    hit = 0
    for k in range(20):
        P = rng.uniform(1, 4); t0 = rng.uniform(0, P); dur = 0.06
        yi = y - depth * (((t - t0) % P) < dur)
        r2 = BoxLeastSquares(t, yi, dy=np.full(len(t), s)).power(np.linspace(P * 0.99, P * 1.01, 400), [0.03, 0.05, 0.08], objective='snr')
        hit += r2.power.max() > max(res.power[i], 7)
    rp = np.sqrt(depth) * 0.47 * 109.1
    print(f'injected depth {depth:.3f} (planet radius ~{rp:.1f} Earth): above the noise peak in {hit}/20')
