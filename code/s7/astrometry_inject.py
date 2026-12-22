"""Positive control for the photocentre test: inject a 3 mas offset of the new light and recover it."""
import numpy as np, pandas as pd
src = open('astrometry.py').read()
for off in [(3.0, 0.0), (0.0, -3.0), (2.0, 2.0)]:
    s = src.replace("o = pd.DataFrame(rows, columns=['transit', 'mjd', 'eta', 'err', 'psi', 'fpar'])",
                    "o = pd.DataFrame(rows, columns=['transit', 'mjd', 'eta', 'err', 'psi', 'fpar'])")
    s = s.replace("T = (o.mjd - 57936.875) / 365.25\nA0 =", f"o['eta'] = o.eta + o.f * ({off[0]} * np.sin(o.psi) + {off[1]} * np.cos(o.psi))\nT = (o.mjd - 57936.875) / 365.25\nA0 =", 1)
    print('injected offset', off)
    exec(s, {})
