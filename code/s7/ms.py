"""Main-sequence locus (Pecaut & Mamajek 2013 table, Gaia bands) and selection helper."""
import numpy as np
# (BP-RP, M_G) points along the dwarf sequence
MS = np.array([(-0.10, 1.0), (0.0, 1.4), (0.20, 2.0), (0.38, 2.7), (0.55, 3.5), (0.70, 4.3), (0.82, 4.8), (0.95, 5.3),
               (1.20, 6.2), (1.40, 6.9), (1.70, 7.7), (1.90, 8.4), (2.20, 9.3), (2.50, 10.3), (2.80, 11.2), (3.20, 12.6),
               (3.70, 13.9), (4.20, 15.2), (4.80, 16.8)])
def ms_mg(bprp):
    return np.interp(bprp, MS[:, 0], MS[:, 1])
def select_ms(gmag, bp, rp, plx, up=1.0, down=1.2):
    bprp = bp - rp
    mg = gmag + 5 * np.log10(np.clip(plx, 1e-3, None) / 100.0)
    d = mg - ms_mg(bprp)
    return (d > -up) & (d < down) & (bprp > -0.1) & (bprp < 4.8), d, mg
